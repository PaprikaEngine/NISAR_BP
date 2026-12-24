//! Radar and orbit parameters.

use crate::geometry::SPEED_OF_LIGHT;

/// Parameters describing the radar and its nominal viewing geometry.
///
/// The defaults are NISAR-like but **not** taken from the product specification;
/// they still have to be checked against it.
#[derive(Debug, Clone, PartialEq)]
pub struct RadarParams {
    /// Centre frequency, Hz.
    pub centre_frequency: f64,
    /// Range (chirp) bandwidth, Hz.
    pub range_bandwidth: f64,
    /// Complex range sampling rate divided by the bandwidth.
    pub range_oversampling: f64,
    /// Pulse repetition frequency, Hz.
    pub prf: f64,
    /// Look angle at the platform, from nadir, to the scene centre, rad.
    pub look_angle: f64,
    /// Azimuth antenna length, m.
    pub antenna_length: f64,
    /// Platform altitude, m.
    pub altitude: f64,
    /// Platform speed, m/s.
    pub platform_speed: f64,
    /// Radius of the spherical Earth, m.
    pub earth_radius: f64,
}

impl Default for RadarParams {
    fn default() -> Self {
        Self {
            centre_frequency: 1257.5e6,
            range_bandwidth: 20e6,
            range_oversampling: 1.2,
            prf: 1910.0,
            look_angle: 35f64.to_radians(),
            antenna_length: 12.0,
            altitude: 747e3,
            // Circular-orbit speed at the default altitude.
            platform_speed: 7483.0,
            earth_radius: 6371e3,
        }
    }
}

impl RadarParams {
    /// Wavelength at the centre frequency, m.
    pub fn wavelength(&self) -> f64 {
        SPEED_OF_LIGHT / self.centre_frequency
    }

    /// Slant-range sample spacing, `c / (2 fs)`, m.
    pub fn range_spacing(&self) -> f64 {
        SPEED_OF_LIGHT / (2.0 * self.range_oversampling * self.range_bandwidth)
    }

    /// Slant-range resolution cell, `c / (2 B)`, m (the peak-to-first-null
    /// distance of the unweighted response; its -3 dB width is 0.886 times this).
    pub fn range_resolution(&self) -> f64 {
        SPEED_OF_LIGHT / (2.0 * self.range_bandwidth)
    }

    /// Number of pulses for which a target at closest range `slant_range` stays
    /// within the azimuth beam of full width `λ / antenna_length`.
    ///
    /// `ground_speed` is the speed of the beam footprint: the platform speed for a
    /// straight line over a plane, less by the ratio of radii for an orbit.
    pub fn aperture_pulses(&self, slant_range: f64, ground_speed: f64) -> usize {
        let beam_width = self.wavelength() / self.antenna_length;
        (slant_range * beam_width / ground_speed * self.prf).ceil() as usize
    }
}
