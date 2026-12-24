//! Ready-made simulation geometries: a trajectory and the ground it looks at.
//!
//! Both are left-looking, broadside (zero squint), with the scene centre at
//! closest approach at time zero and neglecting Earth rotation.

use crate::{
    geometry::{Trajectory, Vec3},
    grid::{GroundPatch, LocalFrame, Surface},
    params::RadarParams,
};

/// A trajectory and the ground patch around the scene centre.
#[derive(Debug, Clone, PartialEq)]
pub struct Scene {
    pub trajectory: Trajectory,
    pub ground: GroundPatch,
}

impl Scene {
    /// Straight flight along +x over the plane z = 0.
    ///
    /// `n_pulses` defaults to the full synthetic aperture of the scene centre.
    pub fn straight_line(params: &RadarParams, n_pulses: Option<usize>) -> Self {
        let platform = Vec3::new(0.0, 0.0, params.altitude);
        let velocity = Vec3::new(params.platform_speed, 0.0, 0.0);
        let centre = Vec3::new(0.0, params.altitude * params.look_angle.tan(), 0.0);
        let n_pulses = n_pulses.unwrap_or_else(|| {
            params.aperture_pulses(platform.distance(centre), params.platform_speed)
        });
        Self {
            trajectory: Trajectory::straight_line(platform, velocity, params.prf, n_pulses),
            ground: GroundPatch {
                frame: LocalFrame::new(centre, Vec3::new(0.0, 0.0, 1.0), platform, velocity),
                surface: Surface::Plane,
            },
        }
    }

    /// Circular orbit around a spherical Earth centred on the origin.
    ///
    /// `n_pulses` defaults to the full synthetic aperture of the scene centre.
    ///
    /// # Panics
    /// If the look direction misses the Earth.
    pub fn circular_orbit(params: &RadarParams, n_pulses: Option<usize>) -> Self {
        let earth_radius = params.earth_radius;
        let orbit_radius = earth_radius + params.altitude;
        let (sin_look, cos_look) = params.look_angle.sin_cos();

        // First intersection of the line of sight with the sphere.
        let under_root = earth_radius.powi(2) - (orbit_radius * sin_look).powi(2);
        assert!(under_root >= 0.0, "look direction misses the Earth");
        let slant_range = orbit_radius * cos_look - under_root.sqrt();

        let platform = Vec3::new(0.0, 0.0, orbit_radius);
        let centre = platform + Vec3::new(0.0, sin_look, -cos_look) * slant_range;
        // Speed at which the zero-Doppler plane sweeps over the scene centre,
        // whose distance from the orbit axis (the y axis) is `centre.z`.
        let ground_speed = params.platform_speed * centre.z / orbit_radius;
        let n_pulses =
            n_pulses.unwrap_or_else(|| params.aperture_pulses(slant_range, ground_speed));
        Self {
            trajectory: Trajectory::circular_orbit(
                orbit_radius,
                params.platform_speed,
                params.prf,
                n_pulses,
            ),
            ground: GroundPatch {
                frame: LocalFrame::new(centre, centre, platform, Vec3::new(1.0, 0.0, 0.0)),
                surface: Surface::Sphere {
                    radius: earth_radius,
                },
            },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scene_centres_are_on_the_ground_at_broadside() {
        let params = RadarParams::default();
        let line = Scene::straight_line(&params, Some(101));
        let orbit = Scene::circular_orbit(&params, Some(101));
        assert_eq!(line.ground.frame.origin.z, 0.0);
        assert!((orbit.ground.frame.origin.norm() - params.earth_radius).abs() < 1e-6);
        for scene in [line, orbit] {
            let line_of_sight = scene.ground.frame.origin - scene.trajectory.positions()[50];
            let cos_look = -line_of_sight.normalized().dot(Vec3::new(0.0, 0.0, 1.0));
            assert!((cos_look.acos() - params.look_angle).abs() < 1e-9);
            assert!(line_of_sight.dot(scene.trajectory.velocity(50)).abs() < 1e-3);
        }
    }

    #[test]
    fn default_aperture_is_a_few_thousand_pulses() {
        let params = RadarParams::default();
        for scene in [
            Scene::straight_line(&params, None),
            Scene::circular_orbit(&params, None),
        ] {
            let n = scene.trajectory.len();
            println!("full aperture: {n} pulses");
            assert!((4000..6000).contains(&n), "{n}");
        }
    }
}
