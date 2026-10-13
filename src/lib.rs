use popgen::stats::{StatRepresentation, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleCounts, PopgenError};
use std::cell::RefCell;
use std::collections::HashMap;
use std::time::SystemTime;

#[derive(Debug, Default)]
pub struct Timers {
    total: RefCell<HashMap<&'static str, u128>>,
}

impl Timers {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn time(&self, bin: &'static str) -> TimerGuard<'_> {
        TimerGuard {
            timers: self,
            start: SystemTime::now(),
            bin,
        }
    }

    pub fn time_it<I>(&self, bin: &'static str, it: I) -> TimeIterator<'_, I> {
        TimeIterator {
            timers: self,
            bin,
            it,
        }
    }

    pub fn get(&self, bin: &'static str) -> Option<u128> {
        self.total.borrow().get(bin).copied()
    }
}

#[derive(Debug)]
pub struct TimerGuard<'t> {
    timers: &'t Timers,
    start: SystemTime,
    bin: &'static str,
}

impl Drop for TimerGuard<'_> {
    fn drop(&mut self) {
        let mut total = self.timers.total.borrow_mut();
        *total.entry(self.bin).or_insert(0) += self.start.elapsed().unwrap().as_micros();
    }
}

pub struct TimeIterator<'t, I> {
    timers: &'t Timers,
    bin: &'static str,
    it: I,
}

impl<'t, I, It> Iterator for TimeIterator<'t, I>
where
    I: Iterator<Item = It>,
{
    type Item = It;

    fn next(&mut self) -> Option<Self::Item> {
        let guard = self.timers.time(self.bin);
        let n = self.it.next();

        drop(guard);
        n
    }
}

#[derive(Debug, Default)]
pub struct MissingRate(usize, usize);

impl UnpolarisedSiteStat for MissingRate {
    fn add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
        self.0 += site.counts().iter().sum::<i64>() as usize;
        self.1 += site.total_alleles() as usize;
        Ok(())
    }
}

impl StatRepresentation<'_> for MissingRate {
    type Output = f64;

    fn as_raw(&self) -> Self::Output {
        self.0 as f64 / self.1 as f64
    }
}

impl TryReduce for MissingRate {
    type Error = popgen::PopgenError;

    fn try_reduce(self, other: Self) -> Result<Self, Self::Error>
    where
        Self: Sized,
    {
        let mut ret = self;
        ret.0 += other.0;
        ret.1 += other.1;

        Ok(ret)
    }
}

#[derive(Debug, Default)]
pub struct NumAlleles(usize);

impl UnpolarisedSiteStat for NumAlleles {
    fn add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
        self.0 += site.total_alleles() as usize;
        Ok(())
    }
}

impl StatRepresentation<'_> for NumAlleles {
    type Output = f64;

    fn as_raw(&self) -> Self::Output {
        self.0 as f64
    }
}

impl TryReduce for NumAlleles {
    type Error = PopgenError;

    fn try_reduce(self, other: Self) -> Result<Self, Self::Error>
    where
        Self: Sized,
    {
        Ok(NumAlleles(self.0 + other.0))
    }
}

#[derive(Debug, Default)]
pub struct NumSites(usize);

impl UnpolarisedSiteStat for NumSites {
    fn add_site(&mut self, _site: AlleleCounts) -> Result<(), PopgenError> {
        self.0 += 1;
        Ok(())
    }
}

impl StatRepresentation<'_> for NumSites {
    type Output = f64;

    fn as_raw(&self) -> Self::Output {
        self.0 as f64
    }
}

impl TryReduce for NumSites {
    type Error = PopgenError;

    fn try_reduce(self, other: Self) -> Result<Self, Self::Error>
    where
        Self: Sized,
    {
        Ok(NumSites(self.0 + other.0))
    }
}
