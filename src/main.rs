//! Lists the available Vulkan devices. Placeholder until the BP processor lands.

use std::error::Error;

use ash::{Entry, khr, vk};

fn main() -> Result<(), Box<dyn Error>> {
    let entry = unsafe { Entry::load()? };
    let app_info = vk::ApplicationInfo::default().api_version(vk::API_VERSION_1_2);

    // MoltenVK is only enumerated when portability drivers are requested.
    let available = unsafe { entry.enumerate_instance_extension_properties(None)? };
    let portability = khr::portability_enumeration::NAME;
    let mut extensions = Vec::new();
    let mut flags = vk::InstanceCreateFlags::empty();
    if available
        .iter()
        .any(|e| e.extension_name_as_c_str() == Ok(portability))
    {
        extensions.push(portability.as_ptr());
        flags |= vk::InstanceCreateFlags::ENUMERATE_PORTABILITY_KHR;
    }

    let create_info = vk::InstanceCreateInfo::default()
        .application_info(&app_info)
        .enabled_extension_names(&extensions)
        .flags(flags);
    let instance = unsafe { entry.create_instance(&create_info, None)? };

    for device in unsafe { instance.enumerate_physical_devices()? } {
        let props = unsafe { instance.get_physical_device_properties(device) };
        let features = unsafe { instance.get_physical_device_features(device) };
        println!(
            "{} ({:?}), Vulkan {}.{}, shaderFloat64={}",
            props.device_name_as_c_str()?.to_string_lossy(),
            props.device_type,
            vk::api_version_major(props.api_version),
            vk::api_version_minor(props.api_version),
            features.shader_float64 == vk::TRUE,
        );
    }

    unsafe { instance.destroy_instance(None) };
    Ok(())
}
