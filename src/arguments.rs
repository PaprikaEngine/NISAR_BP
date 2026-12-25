//! Options of commands, `--name value`.

use std::{error::Error, str::FromStr};

pub type Result<T> = std::result::Result<T, Box<dyn Error>>;

/// Options as given, `--name value`.
pub struct Arguments<'a>(Vec<(&'a str, &'a str)>);

impl<'a> Arguments<'a> {
    pub fn new(mut args: &[&'a str], known: &[&str], flags: &[&str]) -> Result<Self> {
        let mut options: Vec<(&str, &str)> = Vec::new();
        while let [name, rest @ ..] = args {
            if options.iter().any(|(n, _)| n == name) {
                return Err(format!("{name} is given twice").into());
            }
            if flags.contains(name) {
                options.push((name, ""));
                args = rest;
                continue;
            }
            if !known.contains(name) {
                return Err(format!("unknown option {name}").into());
            }
            let [value, rest @ ..] = rest else {
                return Err(format!("{name} needs a value").into());
            };
            options.push((name, value));
            args = rest;
        }
        Ok(Self(options))
    }

    pub fn get(&self, name: &str) -> Option<&'a str> {
        self.0.iter().find(|(n, _)| *n == name).map(|(_, v)| *v)
    }

    pub fn required(&self, name: &str) -> Result<&'a str> {
        self.get(name)
            .ok_or_else(|| format!("{name} is required").into())
    }

    pub fn parse<T: FromStr>(&self, name: &str) -> Result<Option<T>> {
        let parse = |v: &str| v.parse().map_err(|_| invalid(name, v));
        self.get(name).map(parse).transpose()
    }

    /// A finite number.
    pub fn number(&self, name: &str) -> Result<Option<f64>> {
        match self.parse::<f64>(name)? {
            Some(v) if !v.is_finite() => Err(invalid(name, &v.to_string())),
            v => Ok(v),
        }
    }
}

pub fn invalid(name: &str, value: &str) -> Box<dyn Error> {
    format!("invalid value for {name}: {value}").into()
}

/// So many finite numbers, separated by commas.
pub fn numbers<const N: usize>(text: &str) -> Option<[f64; N]> {
    let values: Option<Vec<f64>> = text.split(',').map(|v| v.parse().ok()).collect();
    let values: [f64; N] = values?.try_into().ok()?;
    values.iter().all(|v| v.is_finite()).then_some(values)
}
