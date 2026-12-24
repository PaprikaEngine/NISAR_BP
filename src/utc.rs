//! UTC epochs as they occur in NISAR products.

use std::{fmt, str::FromStr};

/// Instant in UTC, to better than a nanosecond.
///
/// Leap seconds are not counted: every day has 86400 s, as in isce3. Differences
/// are wrong by a second across a leap second, and only there.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct UtcTime {
    /// Whole seconds since 1970-01-01T00:00:00.
    seconds: i64,
    /// Rest, in `[0, 1)` s.
    fraction: f64,
}

/// Text that is not a date and time.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParseUtcError(String);

impl fmt::Display for ParseUtcError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "not a UTC time (YYYY-mm-ddTHH:MM:SS[.s]): {:?}", self.0)
    }
}

impl std::error::Error for ParseUtcError {}

/// Days from 1970-01-01 to a date of the (proleptic) Gregorian calendar.
fn days_from_date(year: i64, month: i64, day: i64) -> i64 {
    // Years start in March, so that the leap day comes last.
    let y = if month <= 2 { year - 1 } else { year };
    let day_of_year = (153 * ((month + 9) % 12) + 2) / 5 + day - 1;
    365 * y + y.div_euclid(4) - y.div_euclid(100) + y.div_euclid(400) + day_of_year - 719_468
}

/// Inverse of [`days_from_date`].
fn date_from_days(days: i64) -> (i64, i64, i64) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let day = z.rem_euclid(146_097);
    let year = (day - day / 1460 + day / 36_524 - day / 146_096) / 365;
    let day_of_year = day - (365 * year + year / 4 - year / 100);
    let m = (5 * day_of_year + 2) / 153;
    let month = if m < 10 { m + 3 } else { m - 9 };
    let year = year + era * 400 + i64::from(month <= 2);
    (year, month, day_of_year - (153 * m + 2) / 5 + 1)
}

impl UtcTime {
    /// This time plus `seconds`.
    pub fn plus(self, seconds: f64) -> Self {
        let sum = self.fraction + seconds;
        let whole = sum.floor();
        // The remainder of a tiny negative number rounds to 1.
        let fraction = (sum - whole).min(1.0 - f64::EPSILON);
        Self {
            seconds: self.seconds + whole as i64,
            fraction,
        }
    }

    /// Seconds from `earlier` to this time.
    pub fn seconds_since(self, earlier: Self) -> f64 {
        (self.seconds - earlier.seconds) as f64 + (self.fraction - earlier.fraction)
    }

    /// Parses the `units` attribute of a time dataset, `seconds since <epoch>`.
    pub fn from_units(units: &str) -> Result<Self, ParseUtcError> {
        units
            .trim()
            .strip_prefix("seconds since ")
            .ok_or_else(|| ParseUtcError(units.into()))?
            .parse()
    }
}

impl FromStr for UtcTime {
    type Err = ParseUtcError;

    /// Accepts `YYYY-mm-dd`, optionally followed by `T` or a space and
    /// `HH:MM:SS`, a fraction of any length, and `Z`.
    fn from_str(s: &str) -> Result<Self, ParseUtcError> {
        parse(s.trim()).ok_or_else(|| ParseUtcError(s.into()))
    }
}

fn parse(s: &str) -> Option<UtcTime> {
    /// Fixed numbers of digits separated by `separator`.
    fn fields(s: &str, separator: char, widths: [usize; 3]) -> Option<[i64; 3]> {
        let mut parts = s.split(separator);
        let mut out = [0; 3];
        for (value, width) in out.iter_mut().zip(widths) {
            let part = parts.next()?;
            if part.len() != width || !part.bytes().all(|b| b.is_ascii_digit()) {
                return None;
            }
            *value = part.parse().ok()?;
        }
        parts.next().is_none().then_some(out)
    }

    let s = s.strip_suffix('Z').unwrap_or(s);
    let (date, time) = s.split_once(['T', ' ']).unwrap_or((s, "00:00:00"));
    let [year, month, day] = fields(date, '-', [4, 2, 2])?;
    let (time, fraction) = time.split_once('.').unwrap_or((time, "0"));
    let [hour, minute, second] = fields(time, ':', [2, 2, 2])?;
    if fraction.is_empty() || !fraction.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let days = days_from_date(year, month, day);
    // The round trip fails for a day the month does not have.
    if date_from_days(days) != (year, month, day) || hour > 23 || minute > 59 || second > 60 {
        return None;
    }
    let midnight = UtcTime {
        seconds: days * 86_400,
        fraction: 0.0,
    };
    let seconds = hour * 3600 + minute * 60 + second;
    Some(UtcTime {
        seconds: midnight.seconds + seconds,
        fraction: format!("0.{fraction}")
            .parse::<f64>()
            .ok()?
            .min(1.0 - f64::EPSILON),
    })
}

impl fmt::Display for UtcTime {
    /// ISO 8601 with nanoseconds.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let nanos = (self.fraction * 1e9).round() as i64;
        let seconds = self.seconds + nanos / 1_000_000_000;
        let (year, month, day) = date_from_days(seconds.div_euclid(86_400));
        let s = seconds.rem_euclid(86_400);
        write!(
            f,
            "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}.{:09}",
            s / 3600,
            s / 60 % 60,
            s % 60,
            nanos % 1_000_000_000
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn known_dates() {
        assert_eq!(days_from_date(1970, 1, 1), 0);
        assert_eq!(days_from_date(2000, 3, 1), 11_017);
        for days in (-200_000..200_000).step_by(37) {
            let (y, m, d) = date_from_days(days);
            assert_eq!(days_from_date(y, m, d), days);
        }
    }

    #[test]
    fn units_round_trip_and_difference() {
        let a = UtcTime::from_units("seconds since 2021-07-01T00:00:00").unwrap();
        let b: UtcTime = "2021-07-01 03:20:03.499890765".parse().unwrap();
        assert!((b.seconds_since(a) - 12_003.499_890_765).abs() < 1e-11);
        assert_eq!(b.to_string(), "2021-07-01T03:20:03.499890765");
        assert_eq!(a.plus(12_003.499_890_765).to_string(), b.to_string());
        assert_eq!(a.plus(-1.0).to_string(), "2021-06-30T23:59:59.000000000");
        assert_eq!("2021-07-01".parse(), Ok(a));
    }

    #[test]
    fn malformed_times_are_rejected() {
        for text in [
            "",
            "2021-02-29",
            "2021-13-01",
            "2021-07-01T24:00:00",
            "2021-07-01T00:00",
            "2021-07-01T00:00:00.",
            "20210701T000000",
            "2021-07-01T00:00:00+01",
            "é021-07-01",
        ] {
            assert!(text.parse::<UtcTime>().is_err(), "{text}");
        }
        assert!(UtcTime::from_units("days since 2021-07-01").is_err());
    }
}
