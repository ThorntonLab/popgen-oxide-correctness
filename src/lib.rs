use popgen::stats::{StatRepresentation, UnpolarisedSiteStat};
use popgen::traits::TryReduce;
use popgen::{AlleleCounts, PopgenError};

#[derive(Debug, Default)]
pub struct MissingRate(usize, usize);

impl UnpolarisedSiteStat for MissingRate {
    fn try_add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
        self.0 += site.counts().iter().sum::<i64>() as usize;
        self.1 += site.total_alleles() as usize;
        Ok(())
    }
}

impl<'stat> StatRepresentation<'_> for MissingRate {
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
    fn try_add_site(&mut self, site: AlleleCounts) -> Result<(), PopgenError> {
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
    fn try_add_site(&mut self, _site: AlleleCounts) -> Result<(), PopgenError> {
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
