//! A minimal Vulkan compute context for the GPU extraction (feature `gpu`).
//!
//! The kernels (`kernels.spv`, compiled from `gpu-kernels/` with rust-gpu) share one
//! descriptor set: two arrays of [`MAXT`] storage buffers, the tables and their insertion
//! orders, then one buffer per binding of [`abi`]. Only Vulkan 1.2 core features that desktop
//! GPUs have are required (64-bit integers and buffer atomics, the Vulkan memory model with
//! device scope, runtime descriptor arrays, subgroup ballots); the subgroup size control of
//! Vulkan 1.3 is used when the device has it.
//!
//! Work is recorded into a command buffer, with a barrier between consecutive commands, and
//! submitted at once; [`Gpu::submit`] waits for it and reads the flags, the table counts and
//! the timestamps of the dispatches, which [`Gpu::profile`] sums by phase.

#[allow(dead_code)]
pub(crate) mod abi;

use abi::*;
use ash::vk;
use std::collections::HashMap;
use std::ffi::{CStr, CString};
use std::sync::{Mutex, MutexGuard, OnceLock};
use std::time::Instant;

/// The kernels, compiled by `gpu-kernels/build.sh`.
static SPV: &[u8] = include_bytes!("kernels.spv");

/// The most bytes of freed device buffers kept for reuse.
const SPARE_MAX: u64 = 1 << 30;

/// The most timestamps per submit.
const NQ: u32 = 8192;

/// Where a buffer lives.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Mem {
    /// Device memory.
    Device,
    /// Host memory, mapped: written by the GPU and read by the host.
    Host,
}

pub(crate) struct Buf {
    buf: vk::Buffer,
    mem: vk::DeviceMemory,
    pub size: u64,
    ptr: *mut u8,
}

// The mapped pointer is only used under the context's lock.
unsafe impl Send for Buf {}

impl Buf {
    /// The contents of a host buffer.
    pub fn bytes(&self) -> &[u8] {
        assert!(!self.ptr.is_null());
        unsafe { std::slice::from_raw_parts(self.ptr, self.size as usize) }
    }
}

/// What a dispatch's time counts towards in the profile.
pub(crate) type Phase = &'static str;

pub(crate) struct Gpu {
    _entry: ash::Entry,
    instance: ash::Instance,
    pub dev: ash::Device,
    pub name: String,
    queue: vk::Queue,
    cpool: vk::CommandPool,
    cb: vk::CommandBuffer,
    fence: vk::Fence,
    qpool: Option<vk::QueryPool>,
    ts_period: f64,
    mem_device: u32,
    mem_host: u32,
    /// The largest buffer the kernels may bind.
    pub max_range: u64,
    /// Whether pipelines may ask for subgroups of 32 lanes.
    sg32: bool,
    dsl: vk::DescriptorSetLayout,
    dpool: vk::DescriptorPool,
    layout: vk::PipelineLayout,
    set: vk::DescriptorSet,
    module: vk::ShaderModule,
    pipes: HashMap<String, vk::Pipeline>,
    /// The buffers of the single bindings, by binding.
    bufs: Vec<Option<Buf>>,
    /// The tables and their orders, by table.
    tabs: Vec<Option<Buf>>,
    ords: Vec<Option<Buf>>,
    dummy: Buf,
    /// The staging buffer of the uploads, filled from the start at each submit, and the
    /// buffer the flags and counts are read back into.
    stage: Buf,
    stage_at: u64,
    readback: Buf,
    /// Buffers to free once the work in flight is done.
    retired: Vec<Buf>,
    /// Device buffers freed during an extraction, kept for reuse: allocating and freeing
    /// gigabytes per degree can take seconds.
    spare: std::cell::RefCell<Vec<Buf>>,
    dirty: bool,
    recording: bool,
    /// Whether the recording has bound the descriptor set, after which it must not change.
    bound: bool,
    /// The labels of the timestamps of this submit (one per dispatch, after it).
    labels: Vec<Phase>,
    /// The flags and counters, and the counts of the tables, after the last submit.
    pub g: Vec<u32>,
    pub cnt: Vec<u32>,
    /// GPU seconds and dispatches by phase, submits, and the host's seconds waiting.
    pub prof: HashMap<Phase, (f64, u64)>,
    pub submits: u64,
    pub wait_secs: f64,
    /// Host seconds allocating and freeing memory, and copying into the staging buffer.
    pub mem_secs: std::cell::Cell<f64>,
    pub copy_secs: f64,
}

// Vulkan handles may be used from any thread; the context is used under a lock.
unsafe impl Send for Gpu {}

fn err(what: &str, e: vk::Result) -> String {
    format!("{what}: {e:?}")
}

impl Gpu {
    /// Sets up the best suitable device, or says why there is none: a discrete GPU first,
    /// then an integrated or virtual one, never a CPU implementation (such as lavapipe or
    /// llvmpipe) unless `CYGV_GPU_DEVICE` names it. `CYGV_GPU_DEVICE` picks a device by its
    /// index in the Vulkan device list or by a part of its name (case-insensitive).
    fn new() -> Result<Gpu, String> {
        unsafe {
            let entry = ash::Entry::load().map_err(|e| format!("no Vulkan library: {e}"))?;
            let app = vk::ApplicationInfo::default().api_version(vk::API_VERSION_1_2);
            let instance = entry
                .create_instance(
                    &vk::InstanceCreateInfo::default().application_info(&app),
                    None,
                )
                .map_err(|e| err("creating a Vulkan instance", e))?;
            // (the entry keeps the Vulkan library loaded: it must outlive the instance)
            match Self::with_instance(entry.clone(), instance.clone()) {
                Ok(g) => Ok(g),
                Err(e) => {
                    instance.destroy_instance(None);
                    drop(entry);
                    Err(e)
                }
            }
        }
    }

    unsafe fn with_instance(entry: ash::Entry, instance: ash::Instance) -> Result<Gpu, String> {
        let pdevs = instance
            .enumerate_physical_devices()
            .map_err(|e| err("listing the devices", e))?;
        let want = std::env::var("CYGV_GPU_DEVICE")
            .ok()
            .filter(|s| !s.is_empty());
        let mut reasons = Vec::new();
        let mut cands: Vec<(u32, vk::PhysicalDevice)> = Vec::new();
        for (i, &p) in pdevs.iter().enumerate() {
            let props = instance.get_physical_device_properties(p);
            let name = CStr::from_ptr(props.device_name.as_ptr()).to_string_lossy();
            let picked = want.as_ref().map(|w| match w.parse::<usize>() {
                Ok(k) => k == i,
                Err(_) => name.to_lowercase().contains(&w.to_lowercase()),
            });
            if picked == Some(false) {
                continue;
            }
            let rank = match props.device_type {
                vk::PhysicalDeviceType::DISCRETE_GPU => 0,
                vk::PhysicalDeviceType::INTEGRATED_GPU => 1,
                vk::PhysicalDeviceType::VIRTUAL_GPU => 2,
                _ => 3,
            };
            if rank == 3 && picked.is_none() {
                reasons.push(format!(
                    "device {i} ({name}): a CPU, only used when CYGV_GPU_DEVICE names it"
                ));
                continue;
            }
            match Self::check(&instance, p) {
                Ok(()) => cands.push((rank, p)),
                Err(e) => reasons.push(format!("device {i} ({name}): {e}")),
            }
        }
        cands.sort_by_key(|c| c.0);
        let Some(&(_, pdev)) = cands.first() else {
            return Err(format!("no suitable device ({})", reasons.join("; ")));
        };
        let props = instance.get_physical_device_properties(pdev);
        let index = pdevs.iter().position(|&p| p == pdev).unwrap_or(0);
        let mut driver = vk::PhysicalDeviceDriverProperties::default();
        let mut p2 = vk::PhysicalDeviceProperties2::default().push_next(&mut driver);
        instance.get_physical_device_properties2(pdev, &mut p2);
        let name = format!(
            "device {index}, {} ({} {}, Vulkan {}.{})",
            CStr::from_ptr(props.device_name.as_ptr()).to_string_lossy(),
            CStr::from_ptr(driver.driver_name.as_ptr()).to_string_lossy(),
            CStr::from_ptr(driver.driver_info.as_ptr()).to_string_lossy(),
            vk::api_version_major(props.api_version),
            vk::api_version_minor(props.api_version)
        );
        // A queue of compute alone if there is one (with timestamps if possible): it keeps
        // clear of the graphics queue, which the display uses.
        let fams = instance.get_physical_device_queue_family_properties(pdev);
        let compute =
            |q: &vk::QueueFamilyProperties| q.queue_flags.contains(vk::QueueFlags::COMPUTE);
        let alone = |q: &vk::QueueFamilyProperties| {
            compute(q) && !q.queue_flags.contains(vk::QueueFlags::GRAPHICS)
        };
        let qf = fams
            .iter()
            .position(|q| alone(q) && q.timestamp_valid_bits > 0)
            .or_else(|| fams.iter().position(alone))
            .or_else(|| fams.iter().position(compute))
            .ok_or("no compute queue")? as u32;
        let qprops = instance.get_physical_device_queue_family_properties(pdev)[qf as usize];
        let mp = instance.get_physical_device_memory_properties(pdev);
        let find = |want: vk::MemoryPropertyFlags, avoid: vk::MemoryPropertyFlags| {
            (0..mp.memory_type_count).find(|&i| {
                let f = mp.memory_types[i as usize].property_flags;
                f.contains(want) && !f.intersects(avoid)
            })
        };
        use vk::MemoryPropertyFlags as M;
        let mem_device = find(M::DEVICE_LOCAL, M::HOST_VISIBLE)
            .or(find(M::DEVICE_LOCAL, M::empty()))
            .ok_or("no device memory")?;
        let mem_host = find(
            M::HOST_VISIBLE | M::HOST_COHERENT | M::HOST_CACHED,
            M::DEVICE_LOCAL,
        )
        .or(find(M::HOST_VISIBLE | M::HOST_COHERENT, M::DEVICE_LOCAL))
        .or(find(M::HOST_VISIBLE | M::HOST_COHERENT, M::empty()))
        .ok_or("no host-visible memory")?;
        // Subgroups of 32 lanes for the leaves' kernels, when the size can be chosen.
        let mut sg32 = false;
        let mut f13 = vk::PhysicalDeviceVulkan13Features::default();
        if props.api_version >= vk::API_VERSION_1_3 {
            let mut sgp = vk::PhysicalDeviceSubgroupSizeControlProperties::default();
            let mut p2 = vk::PhysicalDeviceProperties2::default().push_next(&mut sgp);
            instance.get_physical_device_properties2(pdev, &mut p2);
            let mut q13 = vk::PhysicalDeviceVulkan13Features::default();
            let mut f2 = vk::PhysicalDeviceFeatures2::default().push_next(&mut q13);
            instance.get_physical_device_features2(pdev, &mut f2);
            sg32 = q13.subgroup_size_control == vk::TRUE
                && sgp.min_subgroup_size <= 32
                && sgp.max_subgroup_size >= 32
                && sgp
                    .required_subgroup_size_stages
                    .contains(vk::ShaderStageFlags::COMPUTE);
            if sg32 {
                f13 = f13.subgroup_size_control(true);
            }
        }
        if std::env::var("CYGV_GPU_SUBGROUP32").is_ok_and(|v| v == "0") {
            sg32 = false;
        }
        let prio = [1.0f32];
        let qci = [vk::DeviceQueueCreateInfo::default()
            .queue_family_index(qf)
            .queue_priorities(&prio)];
        let f10 = vk::PhysicalDeviceFeatures::default().shader_int64(true);
        let mut f12 = vk::PhysicalDeviceVulkan12Features::default()
            .shader_buffer_int64_atomics(true)
            .vulkan_memory_model(true)
            .vulkan_memory_model_device_scope(true)
            .descriptor_indexing(true)
            .runtime_descriptor_array(true);
        let mut dci = vk::DeviceCreateInfo::default()
            .queue_create_infos(&qci)
            .enabled_features(&f10)
            .push_next(&mut f12);
        if sg32 {
            dci = dci.push_next(&mut f13);
        }
        let dev = instance
            .create_device(pdev, &dci, None)
            .map_err(|e| err("creating the device", e))?;
        let queue = dev.get_device_queue(qf, 0);
        let cpool = dev
            .create_command_pool(
                &vk::CommandPoolCreateInfo::default()
                    .queue_family_index(qf)
                    .flags(vk::CommandPoolCreateFlags::RESET_COMMAND_BUFFER),
                None,
            )
            .map_err(|e| err("command pool", e))?;
        let cb = dev
            .allocate_command_buffers(
                &vk::CommandBufferAllocateInfo::default()
                    .command_pool(cpool)
                    .command_buffer_count(1),
            )
            .map_err(|e| err("command buffer", e))?[0];
        let fence = dev
            .create_fence(&vk::FenceCreateInfo::default(), None)
            .map_err(|e| err("fence", e))?;
        let qpool = if qprops.timestamp_valid_bits > 0 {
            dev.create_query_pool(
                &vk::QueryPoolCreateInfo::default()
                    .query_type(vk::QueryType::TIMESTAMP)
                    .query_count(NQ),
                None,
            )
            .ok()
        } else {
            None
        };
        let spv = ash::util::read_spv(&mut std::io::Cursor::new(SPV)).map_err(|e| e.to_string())?;
        let module = dev
            .create_shader_module(&vk::ShaderModuleCreateInfo::default().code(&spv), None)
            .map_err(|e| err("shader module", e))?;
        let mut bindings = Vec::new();
        for b in 0..NB {
            bindings.push(
                vk::DescriptorSetLayoutBinding::default()
                    .binding(b)
                    .descriptor_type(vk::DescriptorType::STORAGE_BUFFER)
                    .descriptor_count(if b == B_ENTS || b == B_ORDS { MAXT } else { 1 })
                    .stage_flags(vk::ShaderStageFlags::COMPUTE),
            );
        }
        let dsl = dev
            .create_descriptor_set_layout(
                &vk::DescriptorSetLayoutCreateInfo::default().bindings(&bindings),
                None,
            )
            .map_err(|e| err("descriptor set layout", e))?;
        let pcr = [vk::PushConstantRange::default()
            .stage_flags(vk::ShaderStageFlags::COMPUTE)
            .size(std::mem::size_of::<Pc>() as u32)];
        let dsls = [dsl];
        let layout = dev
            .create_pipeline_layout(
                &vk::PipelineLayoutCreateInfo::default()
                    .set_layouts(&dsls)
                    .push_constant_ranges(&pcr),
                None,
            )
            .map_err(|e| err("pipeline layout", e))?;
        let sizes = [vk::DescriptorPoolSize::default()
            .ty(vk::DescriptorType::STORAGE_BUFFER)
            .descriptor_count(2 * MAXT + NB)];
        let dpool = dev
            .create_descriptor_pool(
                &vk::DescriptorPoolCreateInfo::default()
                    .max_sets(1)
                    .pool_sizes(&sizes),
                None,
            )
            .map_err(|e| err("descriptor pool", e))?;
        let set = dev
            .allocate_descriptor_sets(
                &vk::DescriptorSetAllocateInfo::default()
                    .descriptor_pool(dpool)
                    .set_layouts(&dsls),
            )
            .map_err(|e| err("descriptor set", e))?[0];
        let null = || Buf {
            buf: vk::Buffer::null(),
            mem: vk::DeviceMemory::null(),
            size: 0,
            ptr: std::ptr::null_mut(),
        };
        let mut g = Gpu {
            _entry: entry,
            instance,
            dev,
            name,
            queue,
            cpool,
            cb,
            fence,
            qpool,
            ts_period: props.limits.timestamp_period as f64,
            mem_device,
            mem_host,
            max_range: (props.limits.max_storage_buffer_range as u64) & !255,
            sg32,
            dsl,
            dpool,
            layout,
            set,
            module,
            pipes: HashMap::new(),
            bufs: (0..NB).map(|_| None).collect(),
            tabs: (0..MAXT).map(|_| None).collect(),
            ords: (0..MAXT).map(|_| None).collect(),
            dummy: null(),
            stage: null(),
            stage_at: 0,
            readback: null(),
            retired: Vec::new(),
            spare: std::cell::RefCell::new(Vec::new()),
            dirty: true,
            recording: false,
            bound: false,
            labels: Vec::new(),
            g: vec![0; G_LEN],
            cnt: vec![0; MAXT as usize],
            prof: HashMap::new(),
            submits: 0,
            wait_secs: 0.0,
            mem_secs: std::cell::Cell::new(0.0),
            copy_secs: 0.0,
        };
        g.dummy = g.alloc(256, Mem::Device)?;
        g.stage = g.alloc(64 << 20, Mem::Host)?;
        g.readback = g.alloc(4096, Mem::Host)?;
        g.ensure(B_G, (G_LEN * 4) as u64)?;
        g.ensure(B_CNT, MAXT as u64 * 4)?;
        g.ensure(B_TINFO, MAXT as u64 * 16)?;
        g.ensure(B_C, (C_LEN * 8) as u64)?;
        Ok(g)
    }

    /// Whether the device has what the kernels need.
    unsafe fn check(instance: &ash::Instance, p: vk::PhysicalDevice) -> Result<(), String> {
        let props = instance.get_physical_device_properties(p);
        if props.api_version < vk::API_VERSION_1_2 {
            return Err("Vulkan 1.2 is needed".into());
        }
        let mut f12 = vk::PhysicalDeviceVulkan12Features::default();
        let mut f2 = vk::PhysicalDeviceFeatures2::default().push_next(&mut f12);
        instance.get_physical_device_features2(p, &mut f2);
        let f10 = f2.features;
        let mut missing = Vec::new();
        if f10.shader_int64 != vk::TRUE {
            missing.push("shaderInt64");
        }
        if f12.shader_buffer_int64_atomics != vk::TRUE {
            missing.push("shaderBufferInt64Atomics");
        }
        if f12.vulkan_memory_model != vk::TRUE || f12.vulkan_memory_model_device_scope != vk::TRUE {
            missing.push("vulkanMemoryModelDeviceScope");
        }
        if f12.runtime_descriptor_array != vk::TRUE {
            missing.push("runtimeDescriptorArray");
        }
        let mut sub = vk::PhysicalDeviceSubgroupProperties::default();
        let mut p2 = vk::PhysicalDeviceProperties2::default().push_next(&mut sub);
        instance.get_physical_device_properties2(p, &mut p2);
        if !sub.supported_stages.contains(vk::ShaderStageFlags::COMPUTE)
            || !sub
                .supported_operations
                .contains(vk::SubgroupFeatureFlags::BASIC | vk::SubgroupFeatureFlags::BALLOT)
        {
            missing.push("subgroup ballots in compute shaders");
        }
        let lim = props.limits;
        if lim.max_per_stage_descriptor_storage_buffers < 2 * MAXT + NB
            || lim.max_descriptor_set_storage_buffers < 2 * MAXT + NB
        {
            missing.push("enough storage buffers per stage");
        }
        if (lim.max_push_constants_size as usize) < std::mem::size_of::<Pc>() {
            missing.push("push constants");
        }
        if lim.max_storage_buffer_range < 1 << 26 {
            missing.push("storage buffers of 64 MB");
        }
        if missing.is_empty() {
            Ok(())
        } else {
            Err(format!("missing {}", missing.join(", ")))
        }
    }

    pub fn alloc(&self, size: u64, mem: Mem) -> Result<Buf, String> {
        let want = size.max(256).next_multiple_of(256);
        if mem == Mem::Device {
            // The smallest spare buffer that fits, if it is at most twice as large.
            let mut spare = self.spare.borrow_mut();
            let best = (0..spare.len())
                .filter(|&i| spare[i].size >= want && spare[i].size <= 2 * want)
                .min_by_key(|&i| spare[i].size);
            if let Some(i) = best {
                return Ok(spare.swap_remove(i));
            }
        }
        let t = Instant::now();
        let mut r = self.alloc_in(size, mem);
        if r.is_err() && !self.spare.borrow().is_empty() {
            // Out of memory: give the spare buffers back and try again.
            self.drop_spare();
            r = self.alloc_in(size, mem);
        }
        let dt = t.elapsed().as_secs_f64();
        self.mem_secs.set(self.mem_secs.get() + dt);
        if dt > 0.05 {
            log::debug!("gpu: allocating {size} bytes of {mem:?} memory took {dt:.2}s");
        }
        r
    }

    fn alloc_in(&self, size: u64, mem: Mem) -> Result<Buf, String> {
        let size = size.max(256).next_multiple_of(256);
        unsafe {
            let buf = self
                .dev
                .create_buffer(
                    &vk::BufferCreateInfo::default().size(size).usage(
                        vk::BufferUsageFlags::STORAGE_BUFFER
                            | vk::BufferUsageFlags::TRANSFER_SRC
                            | vk::BufferUsageFlags::TRANSFER_DST,
                    ),
                    None,
                )
                .map_err(|e| err("buffer", e))?;
            let req = self.dev.get_buffer_memory_requirements(buf);
            let mt = if mem == Mem::Host {
                self.mem_host
            } else {
                self.mem_device
            };
            let m = match self.dev.allocate_memory(
                &vk::MemoryAllocateInfo::default()
                    .allocation_size(req.size)
                    .memory_type_index(mt),
                None,
            ) {
                Ok(m) => m,
                Err(e) => {
                    self.dev.destroy_buffer(buf, None);
                    return Err(format!("allocating {size} bytes: {e:?}"));
                }
            };
            self.dev
                .bind_buffer_memory(buf, m, 0)
                .map_err(|e| err("bind", e))?;
            let ptr = if mem == Mem::Host {
                self.dev
                    .map_memory(m, 0, vk::WHOLE_SIZE, vk::MemoryMapFlags::empty())
                    .map_err(|e| err("map", e))? as *mut u8
            } else {
                std::ptr::null_mut()
            };
            Ok(Buf {
                buf,
                mem: m,
                size,
                ptr,
            })
        }
    }

    fn free_now(&self, b: Buf) {
        if b.ptr.is_null() && b.size >= 1 << 20 {
            // Keep at most SPARE_MAX bytes: more would crowd the tables out of device memory.
            let mut spare = self.spare.borrow_mut();
            spare.push(b);
            let mut total: u64 = spare.iter().map(|x| x.size).sum();
            while total > SPARE_MAX {
                let i = (0..spare.len()).max_by_key(|&i| spare[i].size).unwrap();
                let x = spare.swap_remove(i);
                total -= x.size;
                self.destroy(x);
            }
            return;
        }
        self.destroy(b);
    }

    /// Frees the spare buffers.
    fn drop_spare(&self) {
        let spare = std::mem::take(&mut *self.spare.borrow_mut());
        for b in spare {
            self.destroy(b);
        }
    }

    fn destroy(&self, b: Buf) {
        let t = Instant::now();
        unsafe {
            if !b.ptr.is_null() {
                self.dev.unmap_memory(b.mem);
            }
            self.dev.destroy_buffer(b.buf, None);
            self.dev.free_memory(b.mem, None);
        }
        self.mem_secs
            .set(self.mem_secs.get() + t.elapsed().as_secs_f64());
    }

    /// Frees a buffer once the work in flight is done.
    pub fn retire(&mut self, b: Buf) {
        if self.recording {
            self.retired.push(b);
        } else {
            self.free_now(b);
        }
    }

    /// Makes the buffer of `binding` (device memory) at least `size` bytes, dropping its
    /// contents if it has to grow. Not while recording, since it changes the descriptors.
    pub fn ensure(&mut self, binding: u32, size: u64) -> Result<(), String> {
        self.ensure_in(binding, size, Mem::Device)
    }

    pub fn ensure_in(&mut self, binding: u32, size: u64, mem: Mem) -> Result<(), String> {
        assert!(
            !self.bound,
            "buffers change before the dispatches of a submit"
        );
        let b = binding as usize;
        if self.bufs[b].as_ref().is_some_and(|x| x.size >= size) {
            return Ok(());
        }
        if size > self.max_range {
            return Err(format!(
                "a buffer of {size} bytes is beyond the device's range"
            ));
        }
        // Grow by at least half, so that a buffer grown step by step costs little.
        let old = self.bufs[b].as_ref().map_or(0, |x| x.size);
        let size = size.max(old + old / 2).min(self.max_range);
        if let Some(old) = self.bufs[b].take() {
            self.retire(old);
        }
        self.bufs[b] = Some(self.alloc(size, mem)?);
        self.dirty = true;
        Ok(())
    }

    /// [`Gpu::ensure`] keeping the contents: the old buffer is copied into the new one.
    pub fn ensure_keep(&mut self, binding: u32, size: u64) -> Result<(), String> {
        let b = binding as usize;
        if self.bufs[b].as_ref().is_some_and(|x| x.size >= size) {
            return Ok(());
        }
        if size > self.max_range {
            return Err(format!(
                "a buffer of {size} bytes is beyond the device's range"
            ));
        }
        let Some(old) = self.bufs[b].take() else {
            return self.ensure(binding, size);
        };
        assert!(
            !self.bound,
            "buffers change before the dispatches of a submit"
        );
        let size = size.max(old.size * 2).min(self.max_range);
        let new = self.alloc(size, Mem::Device)?;
        self.begin();
        self.barrier();
        unsafe {
            self.dev.cmd_copy_buffer(
                self.cb,
                old.buf,
                new.buf,
                &[vk::BufferCopy::default().size(old.size)],
            )
        };
        self.bufs[b] = Some(new);
        self.retire(old);
        self.dirty = true;
        Ok(())
    }

    pub fn buf(&self, binding: u32) -> &Buf {
        self.bufs[binding as usize].as_ref().expect("allocated")
    }

    /// Puts a table and its order in slot `t`, retiring what was there.
    pub fn set_tab(&mut self, t: u32, ents: Option<Buf>, ords: Option<Buf>) {
        assert!(
            !self.bound,
            "tables change before the dispatches of a submit"
        );
        let t = t as usize;
        if let Some(b) = std::mem::replace(&mut self.tabs[t], ents) {
            self.retire(b);
        }
        if let Some(b) = std::mem::replace(&mut self.ords[t], ords) {
            self.retire(b);
        }
        self.dirty = true;
    }

    /// Takes the table and order of slot `t` out, leaving it empty.
    pub fn take_tab(&mut self, t: u32) -> (Option<Buf>, Option<Buf>) {
        assert!(
            !self.bound,
            "tables change before the dispatches of a submit"
        );
        self.dirty = true;
        (self.tabs[t as usize].take(), self.ords[t as usize].take())
    }

    pub fn tab_buf(&self, t: u32) -> Option<&Buf> {
        self.tabs[t as usize].as_ref()
    }

    fn update_set(&mut self) {
        if !self.dirty {
            return;
        }
        self.dirty = false;
        let d = &self.dummy;
        let info = |b: Option<&Buf>| {
            vk::DescriptorBufferInfo::default()
                .buffer(b.unwrap_or(d).buf)
                .range(vk::WHOLE_SIZE)
        };
        let tinf: Vec<_> = self.tabs.iter().map(|t| info(t.as_ref())).collect();
        let oinf: Vec<_> = self.ords.iter().map(|t| info(t.as_ref())).collect();
        let binf: Vec<[vk::DescriptorBufferInfo; 1]> = (0..NB as usize)
            .map(|i| [info(self.bufs[i].as_ref())])
            .collect();
        let mut w = vec![
            vk::WriteDescriptorSet::default()
                .dst_set(self.set)
                .dst_binding(B_ENTS)
                .descriptor_type(vk::DescriptorType::STORAGE_BUFFER)
                .buffer_info(&tinf),
            vk::WriteDescriptorSet::default()
                .dst_set(self.set)
                .dst_binding(B_ORDS)
                .descriptor_type(vk::DescriptorType::STORAGE_BUFFER)
                .buffer_info(&oinf),
        ];
        for (i, inf) in binf.iter().enumerate().skip(2) {
            w.push(
                vk::WriteDescriptorSet::default()
                    .dst_set(self.set)
                    .dst_binding(i as u32)
                    .descriptor_type(vk::DescriptorType::STORAGE_BUFFER)
                    .buffer_info(inf),
            );
        }
        unsafe { self.dev.update_descriptor_sets(&w, &[]) };
    }

    fn pipe(&mut self, name: &str, sg32: bool) -> Result<vk::Pipeline, String> {
        let key = format!("{name}{}", if sg32 { "@32" } else { "" });
        if let Some(&p) = self.pipes.get(&key) {
            return Ok(p);
        }
        let cname = CString::new(name).unwrap();
        let mut req = vk::PipelineShaderStageRequiredSubgroupSizeCreateInfo::default()
            .required_subgroup_size(32);
        let mut stage = vk::PipelineShaderStageCreateInfo::default()
            .stage(vk::ShaderStageFlags::COMPUTE)
            .module(self.module)
            .name(&cname);
        if sg32 && self.sg32 {
            stage = stage.push_next(&mut req);
        }
        let p = unsafe {
            self.dev
                .create_compute_pipelines(
                    vk::PipelineCache::null(),
                    &[vk::ComputePipelineCreateInfo::default()
                        .stage(stage)
                        .layout(self.layout)],
                    None,
                )
                .map_err(|e| err(&format!("pipeline {name}"), e.1))?[0]
        };
        self.pipes.insert(key, p);
        Ok(p)
    }

    /// Whether commands are recorded but not submitted.
    pub fn is_recording(&self) -> bool {
        self.recording
    }

    /// Starts recording (once per submit).
    pub fn begin(&mut self) {
        if self.recording {
            return;
        }
        unsafe {
            self.dev
                .reset_command_buffer(self.cb, vk::CommandBufferResetFlags::empty())
                .unwrap();
            self.dev
                .begin_command_buffer(
                    self.cb,
                    &vk::CommandBufferBeginInfo::default()
                        .flags(vk::CommandBufferUsageFlags::ONE_TIME_SUBMIT),
                )
                .unwrap();
            if let Some(q) = self.qpool {
                self.dev.cmd_reset_query_pool(self.cb, q, 0, NQ);
                self.dev
                    .cmd_write_timestamp(self.cb, vk::PipelineStageFlags::TOP_OF_PIPE, q, 0);
            }
        }
        self.labels.clear();
        self.stage_at = 0;
        self.recording = true;
    }

    fn barrier(&self) {
        let mb = [vk::MemoryBarrier::default()
            .src_access_mask(vk::AccessFlags::SHADER_WRITE | vk::AccessFlags::TRANSFER_WRITE)
            .dst_access_mask(
                vk::AccessFlags::SHADER_READ
                    | vk::AccessFlags::SHADER_WRITE
                    | vk::AccessFlags::TRANSFER_READ
                    | vk::AccessFlags::TRANSFER_WRITE,
            )];
        let st = vk::PipelineStageFlags::COMPUTE_SHADER | vk::PipelineStageFlags::TRANSFER;
        unsafe {
            self.dev.cmd_pipeline_barrier(
                self.cb,
                st,
                st,
                vk::DependencyFlags::empty(),
                &mb,
                &[],
                &[],
            )
        };
    }

    /// Records a dispatch of `groups` workgroups of the kernel `name`, after a barrier.
    pub fn dispatch(
        &mut self,
        name: &str,
        pc: &Pc,
        groups: u32,
        phase: Phase,
        sg32: bool,
    ) -> Result<(), String> {
        let p = self.pipe(name, sg32)?;
        self.begin();
        if self.dirty {
            assert!(
                !self.bound,
                "descriptors change before the dispatches of a submit"
            );
            self.update_set();
        }
        self.bound = true;
        self.barrier();
        unsafe {
            self.dev
                .cmd_bind_pipeline(self.cb, vk::PipelineBindPoint::COMPUTE, p);
            self.dev.cmd_bind_descriptor_sets(
                self.cb,
                vk::PipelineBindPoint::COMPUTE,
                self.layout,
                0,
                &[self.set],
                &[],
            );
            let bytes =
                std::slice::from_raw_parts(pc as *const Pc as *const u8, std::mem::size_of::<Pc>());
            self.dev.cmd_push_constants(
                self.cb,
                self.layout,
                vk::ShaderStageFlags::COMPUTE,
                0,
                bytes,
            );
            self.dev.cmd_dispatch(self.cb, groups.clamp(1, 65535), 1, 1);
        }
        self.stamp(phase);
        Ok(())
    }

    fn stamp(&mut self, phase: Phase) {
        if let Some(q) = self.qpool {
            let i = self.labels.len() as u32 + 1;
            if i < NQ {
                unsafe {
                    self.dev.cmd_write_timestamp(
                        self.cb,
                        vk::PipelineStageFlags::BOTTOM_OF_PIPE,
                        q,
                        i,
                    )
                };
                self.labels.push(phase);
            }
        }
    }

    /// Fills `size` bytes from `off` of a binding's buffer with the word `v`.
    pub fn fill(&mut self, binding: u32, off: u64, size: u64, v: u32) {
        self.begin();
        self.barrier();
        let b = self.buf(binding).buf;
        unsafe { self.dev.cmd_fill_buffer(self.cb, b, off, size, v) };
    }

    /// Zeroes table `t` (all of it) and its count.
    pub fn zero_tab(&mut self, t: u32) {
        self.begin();
        self.barrier();
        let b = self.tabs[t as usize].as_ref().expect("table").buf;
        unsafe { self.dev.cmd_fill_buffer(self.cb, b, 0, vk::WHOLE_SIZE, 0) };
        self.fill(B_CNT, 4 * t as u64, 4, 0);
    }

    /// Copies `size` bytes between bindings.
    pub fn copy(&mut self, from: u32, to: u32, size: u64) {
        if size == 0 {
            return;
        }
        self.begin();
        self.barrier();
        let (a, b) = (self.buf(from).buf, self.buf(to).buf);
        unsafe {
            self.dev
                .cmd_copy_buffer(self.cb, a, b, &[vk::BufferCopy::default().size(size)])
        };
    }

    /// Uploads `data` to a binding's buffer at `off`, through the staging buffer.
    pub fn upload(&mut self, binding: u32, off: u64, data: &[u8]) -> Result<(), String> {
        let mut done = 0;
        while done < data.len() {
            if self.stage_at + 256 > self.stage.size {
                self.submit()?;
            }
            self.begin();
            let room = (self.stage.size - self.stage_at) as usize;
            let n = (data.len() - done).min(room);
            let t = Instant::now();
            unsafe {
                std::ptr::copy_nonoverlapping(
                    data[done..].as_ptr(),
                    self.stage.ptr.add(self.stage_at as usize),
                    n,
                )
            };
            self.copy_secs += t.elapsed().as_secs_f64();
            self.barrier();
            let b = self.buf(binding).buf;
            unsafe {
                self.dev.cmd_copy_buffer(
                    self.cb,
                    self.stage.buf,
                    b,
                    &[vk::BufferCopy::default()
                        .src_offset(self.stage_at)
                        .dst_offset(off + done as u64)
                        .size(n as u64)],
                )
            };
            self.stage_at = (self.stage_at + n as u64).next_multiple_of(256);
            done += n;
        }
        Ok(())
    }

    /// Ends the recording, submits it and waits; then reads the flags, the counts and the
    /// timestamps.
    pub fn submit(&mut self) -> Result<(), String> {
        self.begin();
        self.barrier();
        unsafe {
            let rb = self.readback.buf;
            self.dev.cmd_copy_buffer(
                self.cb,
                self.buf(B_G).buf,
                rb,
                &[vk::BufferCopy::default().size((G_LEN * 4) as u64)],
            );
            self.dev.cmd_copy_buffer(
                self.cb,
                self.buf(B_CNT).buf,
                rb,
                &[vk::BufferCopy::default()
                    .dst_offset(2048)
                    .size(MAXT as u64 * 4)],
            );
            self.dev
                .end_command_buffer(self.cb)
                .map_err(|e| err("end", e))?;
            let cbs = [self.cb];
            let t = Instant::now();
            self.dev
                .queue_submit(
                    self.queue,
                    &[vk::SubmitInfo::default().command_buffers(&cbs)],
                    self.fence,
                )
                .map_err(|e| err("submit", e))?;
            // A submit that takes this long is a bug: give up (the CPU takes over) rather
            // than wait for the driver's timeout.
            let limit = std::env::var("CYGV_GPU_TIMEOUT")
                .ok()
                .and_then(|v| v.parse::<u64>().ok())
                .unwrap_or(60);
            self.dev
                .wait_for_fences(&[self.fence], true, limit * 1_000_000_000)
                .map_err(|e| err("wait (a stuck kernel, or the device was lost)", e))?;
            self.wait_secs += t.elapsed().as_secs_f64();
            self.dev
                .reset_fences(&[self.fence])
                .map_err(|e| err("fence", e))?;
        }
        self.recording = false;
        self.bound = false;
        self.submits += 1;
        let rb = self.readback.bytes();
        for (i, x) in self.g.iter_mut().enumerate() {
            *x = u32::from_le_bytes(rb[4 * i..4 * i + 4].try_into().unwrap());
        }
        for (i, x) in self.cnt.iter_mut().enumerate() {
            *x = u32::from_le_bytes(rb[2048 + 4 * i..2048 + 4 * i + 4].try_into().unwrap());
        }
        if let (Some(q), n) = (self.qpool, self.labels.len()) {
            if n > 0 {
                let mut ts = vec![0u64; n + 1];
                unsafe {
                    self.dev
                        .get_query_pool_results(
                            q,
                            0,
                            &mut ts,
                            vk::QueryResultFlags::TYPE_64 | vk::QueryResultFlags::WAIT,
                        )
                        .map_err(|e| err("timestamps", e))?;
                }
                for (i, &l) in self.labels.iter().enumerate() {
                    let dt = ts[i + 1].saturating_sub(ts[i]) as f64 * self.ts_period * 1e-9;
                    let e = self.prof.entry(l).or_insert((0.0, 0));
                    e.0 += dt;
                    e.1 += 1;
                }
            }
        }
        for b in std::mem::take(&mut self.retired) {
            self.free_now(b);
        }
        match self.g[G_FATAL] {
            0 => Ok(()),
            FATAL_OVERFLOW => Err("the overflow buffer filled up".into()),
            FATAL_REHASH => Err("a growing table lost an entry".into()),
            _ => Err("a lookup probed or waited too long".into()),
        }
    }

    /// Frees every buffer but the small ones, e.g. after an extraction, which may have
    /// stopped in the middle of a recording: that is dropped, once the device is idle.
    pub fn release(&mut self) {
        if self.recording {
            unsafe {
                let _ = self.dev.device_wait_idle();
                let _ = self.dev.end_command_buffer(self.cb);
                let _ = self.dev.reset_fences(&[self.fence]);
            }
            self.recording = false;
            self.bound = false;
        }
        for b in std::mem::take(&mut self.retired) {
            self.free_now(b);
        }
        for t in 0..MAXT {
            let (a, b) = self.take_tab(t);
            a.into_iter().chain(b).for_each(|x| self.free_now(x));
        }
        for b in 0..NB {
            if ![B_G, B_CNT, B_TINFO, B_C].contains(&b) {
                if let Some(x) = self.bufs[b as usize].take() {
                    self.free_now(x);
                }
            }
        }
        self.drop_spare();
        self.dirty = true;
    }

    /// The GPU time by phase, largest first, and the submits and host waits.
    pub fn profile(&self) -> String {
        let mut v: Vec<_> = self.prof.iter().collect();
        v.sort_by(|a, b| b.1 .0.total_cmp(&a.1 .0));
        let total: f64 = v.iter().map(|x| x.1 .0).sum();
        let mut s = format!(
            "GPU {total:.3}s in {} submits (host waited {:.3}s, memory {:.3}s, staging {:.3}s):",
            self.submits,
            self.wait_secs,
            self.mem_secs.get(),
            self.copy_secs
        );
        for (k, (t, n)) in v {
            s += &format!(" {k} {t:.3}s/{n}");
        }
        s
    }

    pub fn reset_profile(&mut self) {
        self.prof.clear();
        self.submits = 0;
        self.wait_secs = 0.0;
        self.mem_secs.set(0.0);
        self.copy_secs = 0.0;
    }
}

impl Drop for Gpu {
    fn drop(&mut self) {
        unsafe {
            let _ = self.dev.device_wait_idle();
            self.release();
            for b in std::mem::take(&mut self.bufs).into_iter().flatten() {
                self.destroy(b);
            }
            for b in [&self.dummy, &self.stage, &self.readback] {
                self.dev.destroy_buffer(b.buf, None);
                self.dev.free_memory(b.mem, None);
            }
            for (_, p) in self.pipes.drain() {
                self.dev.destroy_pipeline(p, None);
            }
            self.dev.destroy_shader_module(self.module, None);
            self.dev.destroy_pipeline_layout(self.layout, None);
            self.dev.destroy_descriptor_pool(self.dpool, None);
            self.dev.destroy_descriptor_set_layout(self.dsl, None);
            if let Some(q) = self.qpool {
                self.dev.destroy_query_pool(q, None);
            }
            self.dev.destroy_fence(self.fence, None);
            self.dev.destroy_command_pool(self.cpool, None);
            self.dev.destroy_device(None);
            self.instance.destroy_instance(None);
        }
    }
}

/// The context, set up on first use; `Err` says why there is no suitable device.
static GPU: OnceLock<Mutex<Result<Gpu, String>>> = OnceLock::new();

/// The GPU context, or why there is none.
pub(crate) fn get() -> Result<MutexGuard<'static, Result<Gpu, String>>, String> {
    let m = GPU.get_or_init(|| {
        let g = Gpu::new();
        match &g {
            Ok(g) => log::info!(
                "gpu: {}{}",
                g.name,
                if g.sg32 { ", subgroups of 32" } else { "" }
            ),
            Err(e) => log::warn!("gpu: {e}; the extraction runs on the CPU"),
        }
        Mutex::new(g)
    });
    m.lock()
        .map_err(|_| "the GPU context was poisoned".to_string())
}

#[cfg(test)]
mod tests {
    /// SHA-256, for the check below.
    fn sha256(data: &[u8]) -> String {
        const K: [u32; 64] = [
            0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
            0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
            0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
            0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
            0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
            0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
            0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
            0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
            0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
            0xc67178f2,
        ];
        let mut h: [u32; 8] = [
            0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a, 0x510e527f, 0x9b05688c, 0x1f83d9ab,
            0x5be0cd19,
        ];
        let mut msg = data.to_vec();
        msg.push(0x80);
        while msg.len() % 64 != 56 {
            msg.push(0);
        }
        msg.extend_from_slice(&(data.len() as u64 * 8).to_be_bytes());
        for block in msg.chunks_exact(64) {
            let mut w = [0u32; 64];
            for i in 0..16 {
                w[i] = u32::from_be_bytes(block[4 * i..4 * i + 4].try_into().unwrap());
            }
            for i in 16..64 {
                let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
                let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
                w[i] = w[i - 16]
                    .wrapping_add(s0)
                    .wrapping_add(w[i - 7])
                    .wrapping_add(s1);
            }
            let mut v = h;
            for i in 0..64 {
                let s1 = v[4].rotate_right(6) ^ v[4].rotate_right(11) ^ v[4].rotate_right(25);
                let ch = (v[4] & v[5]) ^ (!v[4] & v[6]);
                let t1 = v[7]
                    .wrapping_add(s1)
                    .wrapping_add(ch)
                    .wrapping_add(K[i])
                    .wrapping_add(w[i]);
                let s0 = v[0].rotate_right(2) ^ v[0].rotate_right(13) ^ v[0].rotate_right(22);
                let maj = (v[0] & v[1]) ^ (v[0] & v[2]) ^ (v[1] & v[2]);
                let t2 = s0.wrapping_add(maj);
                v = [
                    t1.wrapping_add(t2),
                    v[0],
                    v[1],
                    v[2],
                    v[3].wrapping_add(t1),
                    v[4],
                    v[5],
                    v[6],
                ];
            }
            for (x, y) in h.iter_mut().zip(v) {
                *x = x.wrapping_add(y);
            }
        }
        h.iter().map(|x| format!("{x:08x}")).collect()
    }

    /// The embedded kernels were built from the kernel sources as they are: `kernels.sha256`,
    /// written by `gpu-kernels/build.sh`, holds the hashes of the sources and of the result.
    /// The kernel crate is not published with this one, so the check needs the repository.
    #[test]
    fn test_kernels_up_to_date() {
        assert_eq!(
            sha256(b"abc"),
            "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        );
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        if !root.join("gpu-kernels").exists() {
            return;
        }
        let list = include_str!("kernels.sha256");
        for line in list.lines() {
            let (hash, path) = line.split_once("  ").unwrap();
            let mut data = std::fs::read(root.join(path)).unwrap();
            if !path.ends_with(".spv") {
                // (a checkout with Windows line endings)
                data = String::from_utf8(data)
                    .unwrap()
                    .replace("\r\n", "\n")
                    .into_bytes();
            }
            assert_eq!(
                sha256(&data),
                hash,
                "{path} changed since src/gpu/kernels.spv was built: run gpu-kernels/build.sh"
            );
        }
    }
}
