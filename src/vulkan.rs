//! Thin owning wrappers around the Vulkan objects needed for compute.
//!
//! Every object is destroyed on drop, after everything created from it.

use std::{fmt, mem::MaybeUninit, str::FromStr, sync::Arc};

use ash::{Entry, khr, vk};

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum VulkanError {
    /// There is no Vulkan loader, driver or device on this system.
    Unavailable(String),
    /// The requested device does not exist.
    NoSuchDevice(String),
    /// The device lacks something, or is too small for the job.
    Unsupported(String),
    InvalidInput(String),
    /// A Vulkan call failed.
    Api {
        call: &'static str,
        result: vk::Result,
    },
}

impl fmt::Display for VulkanError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Unavailable(why) => write!(f, "Vulkan is not available: {why}"),
            Self::NoSuchDevice(why) => write!(f, "no such Vulkan device: {why}"),
            Self::Unsupported(why) => write!(f, "not supported by the Vulkan device: {why}"),
            Self::InvalidInput(why) => write!(f, "invalid input: {why}"),
            Self::Api { call, result } => write!(f, "{call} failed: {result} ({result:?})"),
        }
    }
}

impl std::error::Error for VulkanError {}

pub type Result<T> = std::result::Result<T, VulkanError>;

/// Names the call that returned an error code.
pub(crate) trait Context<T> {
    fn context(self, call: &'static str) -> Result<T>;
}

impl<T> Context<T> for std::result::Result<T, vk::Result> {
    fn context(self, call: &'static str) -> Result<T> {
        self.map_err(|result| VulkanError::Api { call, result })
    }
}

/// Which device to use.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum DeviceSelector {
    /// The first discrete GPU, else integrated GPU, else anything.
    #[default]
    Best,
    /// Position in [`list_devices`].
    Index(usize),
    /// The first device whose name contains this, ignoring case.
    Name(String),
}

impl FromStr for DeviceSelector {
    type Err = std::convert::Infallible;

    /// A number is an index, anything else a name.
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        Ok(s.parse()
            .map_or_else(|_| Self::Name(s.to_owned()), Self::Index))
    }
}

/// Properties of a device that matter here.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DeviceInfo {
    pub name: String,
    pub kind: vk::PhysicalDeviceType,
    pub api_version: u32,
    pub shader_float64: bool,
    pub max_storage_buffer_range: u32,
    /// Size of the largest device-local heap, bytes.
    pub device_memory: u64,
}

impl fmt::Display for DeviceInfo {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} ({:?}), Vulkan {}.{}, shaderFloat64={}, {:.1} GiB, storage buffers up to {} MiB",
            self.name,
            self.kind,
            vk::api_version_major(self.api_version),
            vk::api_version_minor(self.api_version),
            self.shader_float64,
            self.device_memory as f64 / f64::from(1 << 30),
            self.max_storage_buffer_range.div_ceil(1 << 20),
        )
    }
}

/// All Vulkan devices of the system.
pub fn list_devices() -> Result<Vec<DeviceInfo>> {
    let instance = Instance::new()?;
    Ok(instance
        .physical_devices()?
        .into_iter()
        .map(|device| instance.info(device))
        .collect())
}

struct Instance {
    raw: ash::Instance,
    /// Keeps the loader library in memory.
    _entry: Entry,
}

impl Drop for Instance {
    fn drop(&mut self) {
        unsafe { self.raw.destroy_instance(None) };
    }
}

impl Instance {
    fn new() -> Result<Self> {
        let entry = load_entry()?;
        // MoltenVK is only enumerated when portability drivers are requested.
        let available = unsafe { entry.enumerate_instance_extension_properties(None) }
            .context("vkEnumerateInstanceExtensionProperties")?;
        let mut extensions = Vec::new();
        let mut flags = vk::InstanceCreateFlags::empty();
        if has_extension(&available, khr::portability_enumeration::NAME) {
            extensions.push(khr::portability_enumeration::NAME.as_ptr());
            flags |= vk::InstanceCreateFlags::ENUMERATE_PORTABILITY_KHR;
        }
        let app_info = vk::ApplicationInfo::default().api_version(vk::API_VERSION_1_2);
        let create_info = vk::InstanceCreateInfo::default()
            .application_info(&app_info)
            .enabled_extension_names(&extensions)
            .flags(flags);
        match unsafe { entry.create_instance(&create_info, None) } {
            Ok(raw) => Ok(Self { raw, _entry: entry }),
            Err(vk::Result::ERROR_INCOMPATIBLE_DRIVER) => {
                Err(VulkanError::Unavailable("no driver found".into()))
            }
            Err(e) => Err(e).context("vkCreateInstance"),
        }
    }

    /// Never empty.
    fn physical_devices(&self) -> Result<Vec<vk::PhysicalDevice>> {
        let devices = unsafe { self.raw.enumerate_physical_devices() }
            .context("vkEnumeratePhysicalDevices")?;
        if devices.is_empty() {
            return Err(VulkanError::Unavailable("no device found".into()));
        }
        Ok(devices)
    }

    fn info(&self, device: vk::PhysicalDevice) -> DeviceInfo {
        let properties = unsafe { self.raw.get_physical_device_properties(device) };
        let features = unsafe { self.raw.get_physical_device_features(device) };
        let memory = unsafe { self.raw.get_physical_device_memory_properties(device) };
        DeviceInfo {
            name: properties
                .device_name_as_c_str()
                .map_or("unnamed".into(), |n| n.to_string_lossy().into_owned()),
            kind: properties.device_type,
            api_version: properties.api_version,
            shader_float64: features.shader_float64 == vk::TRUE,
            max_storage_buffer_range: properties.limits.max_storage_buffer_range,
            device_memory: memory
                .memory_heaps_as_slice()
                .iter()
                .filter(|h| h.flags.contains(vk::MemoryHeapFlags::DEVICE_LOCAL))
                .map(|h| h.size)
                .max()
                .unwrap_or(0),
        }
    }

    /// Family for compute, preferably without graphics so that the desktop stays
    /// responsive.
    fn compute_family(&self, device: vk::PhysicalDevice) -> Option<u32> {
        let families = unsafe { self.raw.get_physical_device_queue_family_properties(device) };
        let compute = |f: &vk::QueueFamilyProperties| {
            f.queue_count > 0 && f.queue_flags.contains(vk::QueueFlags::COMPUTE)
        };
        families
            .iter()
            .position(|f| compute(f) && !f.queue_flags.contains(vk::QueueFlags::GRAPHICS))
            .or_else(|| families.iter().position(compute))
            .map(|i| i as u32)
    }

    fn select(&self, selector: &DeviceSelector) -> Result<vk::PhysicalDevice> {
        let devices = self.physical_devices()?;
        let names = || {
            let names = devices.iter().map(|&d| self.info(d).name);
            names.collect::<Vec<_>>().join(", ")
        };
        match selector {
            DeviceSelector::Best => Ok(devices
                .iter()
                .copied()
                .min_by_key(|&d| match self.info(d).kind {
                    vk::PhysicalDeviceType::DISCRETE_GPU => 0,
                    vk::PhysicalDeviceType::INTEGRATED_GPU => 1,
                    vk::PhysicalDeviceType::VIRTUAL_GPU => 2,
                    vk::PhysicalDeviceType::CPU => 3,
                    _ => 4,
                })
                .expect("there is at least one device")),
            DeviceSelector::Index(i) => devices.get(*i).copied().ok_or_else(|| {
                VulkanError::NoSuchDevice(format!("index {i}; available: {}", names()))
            }),
            DeviceSelector::Name(name) => devices
                .iter()
                .copied()
                .find(|&d| {
                    let device = self.info(d).name.to_lowercase();
                    device.contains(&name.to_lowercase())
                })
                .ok_or_else(|| {
                    VulkanError::NoSuchDevice(format!("\"{name}\"; available: {}", names()))
                }),
        }
    }
}

fn load_entry() -> Result<Entry> {
    let error = match unsafe { Entry::load() } {
        Ok(entry) => return Ok(entry),
        Err(e) => e,
    };
    // The dynamic linker of macOS does not search the SDK or Homebrew on arm64.
    if cfg!(target_os = "macos") {
        let sdk = std::env::var("VULKAN_SDK").map(|sdk| format!("{sdk}/lib"));
        let directories = [
            sdk.unwrap_or_default(),
            "/opt/homebrew/lib".into(),
            "/usr/local/lib".into(),
        ];
        for directory in directories.iter().filter(|d| !d.is_empty()) {
            if let Ok(entry) = unsafe { Entry::load_from(format!("{directory}/libvulkan.1.dylib")) }
            {
                return Ok(entry);
            }
        }
    }
    Err(VulkanError::Unavailable(format!(
        "cannot load the Vulkan loader ({error})"
    )))
}

fn has_extension(available: &[vk::ExtensionProperties], name: &std::ffi::CStr) -> bool {
    available
        .iter()
        .any(|e| e.extension_name_as_c_str() == Ok(name))
}

/// Logical device with one compute queue.
pub(crate) struct Device {
    pub raw: ash::Device,
    pub info: DeviceInfo,
    physical: vk::PhysicalDevice,
    pub limits: vk::PhysicalDeviceLimits,
    pub max_allocation: u64,
    pub queue: vk::Queue,
    pub queue_family: u32,
    memory: vk::PhysicalDeviceMemoryProperties,
    _instance: Instance,
}

impl Drop for Device {
    fn drop(&mut self) {
        unsafe {
            // Nothing can be done about an error here.
            let _ = self.raw.device_wait_idle();
            self.raw.destroy_device(None);
        }
    }
}

impl Device {
    pub fn new(selector: &DeviceSelector, float64: bool) -> Result<Arc<Self>> {
        let instance = Instance::new()?;
        let physical = instance.select(selector)?;
        let info = instance.info(physical);
        let unsupported = |what: &str| VulkanError::Unsupported(format!("{}: {what}", info.name));
        if info.api_version < vk::API_VERSION_1_1 {
            return Err(unsupported("Vulkan 1.1 is required"));
        }
        if float64 && !info.shader_float64 {
            return Err(unsupported("no shaderFloat64"));
        }
        let queue_family = instance
            .compute_family(physical)
            .ok_or_else(|| unsupported("no compute queue"))?;

        // The specification requires enabling this one where it exists.
        let available = unsafe { instance.raw.enumerate_device_extension_properties(physical) }
            .context("vkEnumerateDeviceExtensionProperties")?;
        let subset = khr::portability_subset::NAME;
        let extensions: Vec<_> = has_extension(&available, subset)
            .then_some(subset.as_ptr())
            .into_iter()
            .collect();
        let queues = [vk::DeviceQueueCreateInfo::default()
            .queue_family_index(queue_family)
            .queue_priorities(&[1.0])];
        let features = vk::PhysicalDeviceFeatures::default().shader_float64(float64);
        let create_info = vk::DeviceCreateInfo::default()
            .queue_create_infos(&queues)
            .enabled_extension_names(&extensions)
            .enabled_features(&features);

        let mut maintenance3 = vk::PhysicalDeviceMaintenance3Properties::default();
        let mut properties = vk::PhysicalDeviceProperties2::default().push_next(&mut maintenance3);
        unsafe {
            instance
                .raw
                .get_physical_device_properties2(physical, &mut properties);
        }
        let limits = properties.properties.limits;
        let memory = unsafe { instance.raw.get_physical_device_memory_properties(physical) };
        let raw = unsafe { instance.raw.create_device(physical, &create_info, None) }
            .context("vkCreateDevice")?;
        Ok(Arc::new(Self {
            queue: unsafe { raw.get_device_queue(queue_family, 0) },
            raw,
            info,
            physical,
            limits,
            max_allocation: maintenance3.max_memory_allocation_size,
            queue_family,
            memory,
            _instance: instance,
        }))
    }

    /// Driver, and the limits and kinds of memory that matter here.
    pub fn describe(&self) -> String {
        let mut subgroup = vk::PhysicalDeviceSubgroupProperties::default();
        let mut driver = vk::PhysicalDeviceDriverProperties::default();
        let mut properties = vk::PhysicalDeviceProperties2::default().push_next(&mut subgroup);
        if self.info.api_version >= vk::API_VERSION_1_2 {
            properties = properties.push_next(&mut driver);
        }
        unsafe {
            let instance = &self._instance.raw;
            instance.get_physical_device_properties2(self.physical, &mut properties);
        }
        let version = properties.properties.driver_version;
        let l = &self.limits;
        type Text<'a> = std::result::Result<&'a std::ffi::CStr, std::ffi::FromBytesUntilNulError>;
        let text = |s: Text| s.map_or(String::new(), |s| s.to_string_lossy().into_owned());
        let mib = |bytes: u64| bytes >> 20;
        let mut lines = vec![
            format!(
                "driver: {} {} ({version:#x})",
                text(driver.driver_name_as_c_str()),
                text(driver.driver_info_as_c_str())
            ),
            format!(
                "work groups: up to {:?}, {} invocations; {} per dispatch; subgroups of {}",
                l.max_compute_work_group_size,
                l.max_compute_work_group_invocations,
                l.max_compute_work_group_count[0],
                subgroup.subgroup_size
            ),
            format!(
                "storage buffers: {} per stage, up to {} MiB; allocations up to {} MiB; {}",
                l.max_per_stage_descriptor_storage_buffers,
                mib(l.max_storage_buffer_range.into()),
                mib(self.max_allocation),
                if self.is_unified() {
                    "memory shared with the CPU"
                } else {
                    "memory behind a bus, staged copies"
                }
            ),
        ];
        for (i, heap) in self.memory.memory_heaps_as_slice().iter().enumerate() {
            let types = self.memory.memory_types_as_slice().iter();
            let kinds: Vec<String> = types
                .filter(|t| t.heap_index as usize == i)
                .map(|t| format!("{:?}", t.property_flags))
                .collect();
            lines.push(format!(
                "heap {i}: {} MiB; {}",
                mib(heap.size),
                kinds.join(", ")
            ));
        }
        lines.join("\n")
    }

    /// Whether CPU and GPU share their memory, so staging copies are pointless.
    /// Discrete GPUs may offer host-visible device memory too, but it is behind the
    /// bus and very slow to read.
    pub fn is_unified(&self) -> bool {
        matches!(
            self.info.kind,
            vk::PhysicalDeviceType::INTEGRATED_GPU | vk::PhysicalDeviceType::CPU
        )
    }

    /// First memory type out of `allowed` with all of the flags, trying `wanted` in
    /// order.
    fn memory_type(&self, allowed: u32, wanted: &[vk::MemoryPropertyFlags]) -> Option<u32> {
        let types = self.memory.memory_types_as_slice();
        wanted.iter().find_map(|&flags| {
            types
                .iter()
                .enumerate()
                .position(|(i, t)| allowed & (1 << i) != 0 && t.property_flags.contains(flags))
                .map(|i| i as u32)
        })
    }
}

/// Buffer with its own memory, persistently mapped if that is host-visible.
struct Buffer {
    device: Arc<Device>,
    raw: vk::Buffer,
    memory: vk::DeviceMemory,
    mapped: Option<*mut u8>,
    size: u64,
}

// SAFETY: the mapping belongs to the buffer and stays valid on any thread. Vulkan
// demands no particular thread, only that access is synchronised, for which `&mut` and
// moving are enough.
unsafe impl Send for Buffer {}

impl Drop for Buffer {
    fn drop(&mut self) {
        unsafe {
            self.device.raw.destroy_buffer(self.raw, None);
            // Also unmaps it. Freeing a null handle does nothing.
            self.device.raw.free_memory(self.memory, None);
        }
    }
}

impl Buffer {
    /// Returns `None` if no memory type fits any of `wanted`.
    fn new(
        device: &Arc<Device>,
        size: u64,
        usage: vk::BufferUsageFlags,
        wanted: &[vk::MemoryPropertyFlags],
    ) -> Result<Option<Self>> {
        let info = vk::BufferCreateInfo::default().size(size).usage(usage);
        let raw = unsafe { device.raw.create_buffer(&info, None) }.context("vkCreateBuffer")?;
        // From here on, dropping `buffer` cleans up.
        let mut buffer = Self {
            device: Arc::clone(device),
            raw,
            memory: vk::DeviceMemory::null(),
            mapped: None,
            size,
        };
        let requirements = unsafe { device.raw.get_buffer_memory_requirements(raw) };
        let Some(index) = device.memory_type(requirements.memory_type_bits, wanted) else {
            return Ok(None);
        };
        let allocation = vk::MemoryAllocateInfo::default()
            .allocation_size(requirements.size)
            .memory_type_index(index);
        buffer.memory =
            unsafe { device.raw.allocate_memory(&allocation, None) }.context("vkAllocateMemory")?;
        unsafe { device.raw.bind_buffer_memory(raw, buffer.memory, 0) }
            .context("vkBindBufferMemory")?;
        if wanted
            .iter()
            .all(|w| w.contains(vk::MemoryPropertyFlags::HOST_VISIBLE))
        {
            let pointer = unsafe {
                let flags = vk::MemoryMapFlags::empty();
                device
                    .raw
                    .map_memory(buffer.memory, 0, vk::WHOLE_SIZE, flags)
            }
            .context("vkMapMemory")?;
            buffer.mapped = Some(pointer.cast());
        }
        Ok(Some(buffer))
    }
}

/// Direction in which a [`SharedBuffer`] is copied.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Transfer {
    Upload,
    Readback,
}

/// Storage buffer whose contents the CPU can access: directly on unified memory,
/// through a staging buffer otherwise.
pub(crate) struct SharedBuffer {
    storage: Buffer,
    staging: Option<Buffer>,
    transfer: Transfer,
}

impl SharedBuffer {
    pub fn new(
        device: &Arc<Device>,
        size: u64,
        transfer: Transfer,
        force_staging: bool,
    ) -> Result<Self> {
        use vk::{BufferUsageFlags as Usage, MemoryPropertyFlags as Memory};
        // Vulkan guarantees a type with these two. Coherent memory needs no flushes.
        let host = Memory::HOST_VISIBLE | Memory::HOST_COHERENT;
        let (host_types, copy_from, copy_to) = match transfer {
            Transfer::Upload => (vec![host], Usage::TRANSFER_DST, Usage::TRANSFER_SRC),
            // Reading uncached memory is slow.
            Transfer::Readback => (
                vec![host | Memory::HOST_CACHED, host],
                Usage::TRANSFER_SRC,
                Usage::TRANSFER_DST,
            ),
        };
        if device.is_unified() && !force_staging {
            let types: Vec<_> = host_types
                .iter()
                .map(|&t| t | Memory::DEVICE_LOCAL)
                .collect();
            if let Some(storage) = Buffer::new(device, size, Usage::STORAGE_BUFFER, &types)? {
                return Ok(Self {
                    storage,
                    staging: None,
                    transfer,
                });
            }
        }
        let missing = || VulkanError::Unsupported("no suitable memory type".into());
        let storage = Buffer::new(
            device,
            size,
            Usage::STORAGE_BUFFER | copy_from,
            &[Memory::DEVICE_LOCAL],
        )?
        .ok_or_else(missing)?;
        let staging = Buffer::new(device, size, copy_to, &host_types)?.ok_or_else(missing)?;
        Ok(Self {
            storage,
            staging: Some(staging),
            transfer,
        })
    }

    /// Makes `buffer` one of at least `size` bytes, keeping it if it already is. The
    /// device must not be using it.
    pub fn ensure(
        buffer: &mut Option<Self>,
        device: &Arc<Device>,
        size: usize,
        transfer: Transfer,
        force_staging: bool,
    ) -> Result<()> {
        if buffer.as_ref().is_none_or(|b| b.storage.size < size as u64) {
            // Frees the old one first.
            *buffer = None;
            *buffer = Some(Self::new(device, size as u64, transfer, force_staging)?);
        }
        Ok(())
    }

    pub fn handle(&self) -> vk::Buffer {
        self.storage.raw
    }

    fn pointer<T>(&self, len: usize) -> *mut T {
        let buffer = self.staging.as_ref().unwrap_or(&self.storage);
        let pointer = buffer.mapped.expect("host buffers are mapped").cast::<T>();
        assert!(size_of::<T>() as u64 * len as u64 <= buffer.size);
        assert!(pointer.is_aligned());
        pointer
    }

    /// First `len` elements of the host side, for writing. The device must not be
    /// using the buffer. The contents reach it with [`Self::record_copy`].
    pub fn write<T>(&mut self, len: usize) -> &mut [MaybeUninit<T>] {
        // SAFETY: mapped for the lifetime of `self`, large enough and aligned.
        unsafe { std::slice::from_raw_parts_mut(self.pointer(len), len) }
    }

    /// First `len` elements of the host side.
    ///
    /// # Safety
    /// The device must have written them as valid `T`, copied them
    /// ([`Self::record_copy`]) and finished.
    pub unsafe fn read<T>(&self, len: usize) -> &[T] {
        unsafe { std::slice::from_raw_parts(self.pointer(len), len) }
    }

    /// Records the copy of the first `size` bytes between host side and device, if
    /// there are two buffers.
    pub fn record_copy(&self, commands: vk::CommandBuffer, size: u64) {
        let Some(staging) = &self.staging else { return };
        let (from, to) = match self.transfer {
            Transfer::Upload => (staging, &self.storage),
            Transfer::Readback => (&self.storage, staging),
        };
        let region = vk::BufferCopy::default().size(size);
        unsafe {
            let device = &self.storage.device.raw;
            device.cmd_copy_buffer(commands, from.raw, to.raw, &[region]);
        }
    }

    pub fn is_staged(&self) -> bool {
        self.staging.is_some()
    }
}

/// Command buffer used for one submission at a time.
pub(crate) struct Commands {
    device: Arc<Device>,
    pool: vk::CommandPool,
    buffer: vk::CommandBuffer,
    fence: vk::Fence,
}

impl Drop for Commands {
    fn drop(&mut self) {
        unsafe {
            self.device.raw.destroy_fence(self.fence, None);
            // Frees the command buffer too.
            self.device.raw.destroy_command_pool(self.pool, None);
        }
    }
}

impl Commands {
    pub fn new(device: &Arc<Device>) -> Result<Self> {
        let info = vk::CommandPoolCreateInfo::default()
            .queue_family_index(device.queue_family)
            .flags(vk::CommandPoolCreateFlags::TRANSIENT);
        let pool = unsafe { device.raw.create_command_pool(&info, None) }
            .context("vkCreateCommandPool")?;
        // From here on, dropping `commands` cleans up.
        let mut commands = Self {
            device: Arc::clone(device),
            pool,
            buffer: vk::CommandBuffer::null(),
            fence: vk::Fence::null(),
        };
        let info = vk::CommandBufferAllocateInfo::default()
            .command_pool(pool)
            .command_buffer_count(1);
        commands.buffer = unsafe { device.raw.allocate_command_buffers(&info) }
            .context("vkAllocateCommandBuffers")?[0];
        let info = vk::FenceCreateInfo::default();
        commands.fence =
            unsafe { device.raw.create_fence(&info, None) }.context("vkCreateFence")?;
        Ok(commands)
    }

    /// Records commands, submits them and waits for them to finish.
    ///
    /// They see the results of all earlier submissions and of all host writes, and
    /// afterwards the host sees theirs. Commands recorded in one call are not
    /// synchronised with each other.
    pub fn run(&self, record: impl FnOnce(vk::CommandBuffer)) -> Result<()> {
        use vk::{AccessFlags as Access, PipelineStageFlags as Stage};
        let (device, commands) = (&self.device.raw, self.buffer);
        let work = Stage::COMPUTE_SHADER | Stage::TRANSFER;
        let writes = Access::SHADER_WRITE | Access::TRANSFER_WRITE;
        let any = writes | Access::SHADER_READ | Access::TRANSFER_READ;
        let barrier = |from, from_access, to, to_access| {
            let barrier = vk::MemoryBarrier::default()
                .src_access_mask(from_access)
                .dst_access_mask(to_access);
            let flags = vk::DependencyFlags::empty();
            unsafe { device.cmd_pipeline_barrier(commands, from, to, flags, &[barrier], &[], &[]) };
        };
        let begin = vk::CommandBufferBeginInfo::default()
            .flags(vk::CommandBufferUsageFlags::ONE_TIME_SUBMIT);
        unsafe {
            device
                .reset_command_pool(self.pool, vk::CommandPoolResetFlags::empty())
                .context("vkResetCommandPool")?;
            device
                .begin_command_buffer(commands, &begin)
                .context("vkBeginCommandBuffer")?;
            barrier(work, writes, work, any);
            record(commands);
            barrier(work, writes, Stage::HOST, Access::HOST_READ);
            device
                .end_command_buffer(commands)
                .context("vkEndCommandBuffer")?;
            device
                .reset_fences(&[self.fence])
                .context("vkResetFences")?;
            let buffers = [commands];
            let submit = vk::SubmitInfo::default().command_buffers(&buffers);
            device
                .queue_submit(self.device.queue, &[submit], self.fence)
                .context("vkQueueSubmit")?;
            let done = device.wait_for_fences(&[self.fence], true, u64::MAX);
            if done.is_err() {
                // The caller is going to free buffers that may still be in use.
                let _ = device.device_wait_idle();
            }
            done.context("vkWaitForFences")
        }
    }
}
