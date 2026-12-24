//! Where the time goes.
//!
//! A [`Profile`] adds up the durations of named stages. Stages may overlap, as some
//! run on other threads, so their sum can exceed the time that has passed.

use std::{
    fmt,
    time::{Duration, Instant},
};

/// Durations of stages, in the order in which they first occurred.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Profile(Vec<(&'static str, Duration)>);

impl Profile {
    pub fn add(&mut self, stage: &'static str, duration: Duration) {
        match self.0.iter_mut().find(|(name, _)| *name == stage) {
            Some((_, sum)) => *sum += duration,
            None => self.0.push((stage, duration)),
        }
    }

    /// Runs `work` and adds the time it took.
    pub fn time<T>(&mut self, stage: &'static str, work: impl FnOnce() -> T) -> T {
        let start = Instant::now();
        let result = work();
        self.add(stage, start.elapsed());
        result
    }

    /// Adds all stages of `other`.
    pub fn merge(&mut self, other: &Self) {
        for &(stage, duration) in &other.0 {
            self.add(stage, duration);
        }
    }

    /// Time spent in `stage`; zero if there was none.
    pub fn get(&self, stage: &str) -> Duration {
        let found = self.0.iter().find(|(name, _)| *name == stage);
        found.map_or(Duration::ZERO, |(_, duration)| *duration)
    }

    pub fn stages(&self) -> &[(&'static str, Duration)] {
        &self.0
    }

    pub fn total(&self) -> Duration {
        self.0.iter().map(|(_, duration)| *duration).sum()
    }
}

impl fmt::Display for Profile {
    /// One line per stage.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for (i, (stage, duration)) in self.0.iter().enumerate() {
            let end = if i == 0 { "" } else { "\n" };
            write!(f, "{end}  {stage:<24} {:>9.3} s", duration.as_secs_f64())?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stages_add_up() {
        let mut a = Profile::default();
        a.add("read", Duration::from_secs(1));
        a.add("compress", Duration::from_secs(2));
        a.add("read", Duration::from_secs(3));
        let mut b = Profile::default();
        assert_eq!(b.time("write", || 7), 7);
        b.merge(&a);
        assert_eq!(b.get("read"), Duration::from_secs(4));
        assert_eq!(b.get("none"), Duration::ZERO);
        assert_eq!(a.total(), Duration::from_secs(6));
        assert_eq!(a.to_string().lines().count(), 2);
    }
}
