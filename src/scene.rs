//! Ready-made simulation geometries: a trajectory and the ground it looks at.
//!
//! All are left-looking, broadside (zero squint), with the scene centre at zero
//! Doppler at time zero. Only [`Scene::earth_fixed_orbit`] has a rotating Earth.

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

/// Rotation rate of the Earth, rad/s.
pub const EARTH_ROTATION: f64 = 7.292_115e-5;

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

    /// Circular orbit around a rotating spherical Earth, in the Earth-fixed frame
    /// (z axis to the north pole).
    ///
    /// `inclination` is that of the orbit, `latitude` that of the point below the
    /// platform at time zero, on the northbound part of the orbit, both in degrees.
    /// `platform_speed` is the inertial speed. The path is not a circle and the
    /// velocity not constant in this frame.
    ///
    /// `n_pulses` defaults to the number during which the sine of the squint angle of
    /// the scene centre changes by `λ / antenna_length`.
    ///
    /// # Panics
    /// If the orbit does not reach the latitude, or the look direction misses the
    /// Earth.
    pub fn earth_fixed_orbit(
        params: &RadarParams,
        inclination: f64,
        latitude: f64,
        n_pulses: Option<usize>,
    ) -> Self {
        let earth_radius = params.earth_radius;
        let orbit_radius = earth_radius + params.altitude;
        let (sin_i, cos_i) = inclination.to_radians().sin_cos();
        let sin_u = latitude.to_radians().sin() / sin_i;
        assert!(sin_u.abs() < 1.0, "the orbit does not reach the latitude");
        let cos_u = (1.0 - sin_u * sin_u).sqrt();
        // The ascending node is on the x axis.
        let north = Vec3::new(0.0, cos_i, sin_i);
        let node = Vec3::new(1.0, 0.0, 0.0);
        let start = node * cos_u + north * sin_u;
        let heading = north * cos_u - node * sin_u;
        let spin = Vec3::new(0.0, 0.0, EARTH_ROTATION);
        let orbit = |n| {
            let circle = (orbit_radius, params.platform_speed);
            Trajectory::rotating_frame_orbit(start, heading, circle, spin, params.prf, n)
        };

        let platform = start * orbit_radius;
        let velocity = heading * params.platform_speed - spin.cross(platform);
        let left = start.cross(velocity).normalized();
        let (sin_look, cos_look) = params.look_angle.sin_cos();
        let under_root = earth_radius.powi(2) - (orbit_radius * sin_look).powi(2);
        assert!(under_root >= 0.0, "look direction misses the Earth");
        let slant_range = orbit_radius * cos_look - under_root.sqrt();
        let centre = platform + (left * sin_look - start * cos_look) * slant_range;

        let n_pulses = n_pulses.unwrap_or_else(|| {
            let around = orbit(3);
            let sine = |n: usize| {
                let line_of_sight = (centre - around.positions()[n]).normalized();
                // The path is as good as straight over three pulses.
                let v = around.position_at(around.times()[n] + 1e-3)
                    - around.position_at(around.times()[n] - 1e-3);
                line_of_sight.dot(v.normalized())
            };
            let per_pulse = 0.5 * (sine(0) - sine(2));
            (params.wavelength() / params.antenna_length / per_pulse).ceil() as usize
        });
        Self {
            trajectory: orbit(n_pulses),
            ground: GroundPatch {
                frame: LocalFrame::new(centre, centre, platform, velocity),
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
    fn earth_fixed_scene_is_at_zero_doppler_at_mid_latitude() {
        let params = RadarParams::default();
        let scene = Scene::earth_fixed_orbit(&params, 98.4, 45.0, None);
        let n = scene.trajectory.len() | 1;
        let scene = Scene::earth_fixed_orbit(&params, 98.4, 45.0, Some(n));
        let origin = scene.ground.frame.origin;
        let latitude = (origin.z / origin.norm()).asin().to_degrees();
        let p = scene.trajectory.positions();
        let v = scene.trajectory.velocity(n / 2);
        let los = (origin - p[n / 2]).normalized();
        println!(
            "{n} pulses, latitude {latitude:.2} deg, speed {:.1} m/s in the Earth-fixed frame",
            v.norm()
        );
        assert!((origin.norm() - params.earth_radius).abs() < 1e-6);
        assert!((40.0..50.0).contains(&latitude));
        assert!(los.dot(v.normalized()).abs() < 1e-8);
        assert!((4000..6000).contains(&n));
        // Westward, across a northbound retrograde track, the Earth's rotation adds.
        assert!(v.norm() > params.platform_speed + 20.0);
        // Not a circular arc: the acceleration has a part along the track.
        let turn = scene.trajectory.velocity(n - 2) - scene.trajectory.velocity(1);
        let along = turn.dot(v.normalized());
        println!(
            "velocity change {:.3} m/s, {along:.3} along track",
            turn.norm()
        );
        // The speed is not constant, unlike on a circular arc.
        assert!(along.abs() > 0.02);
    }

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
