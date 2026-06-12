use popgen::stats::{GlobalStatistic, SiteComposable};
use popgen::{PopgenError, PopgenResult, SiteCounts};

#[derive(Debug, Default)]
pub struct MissingRate(usize, usize);

impl GlobalStatistic for MissingRate {
    fn try_add_site(&mut self, site: SiteCounts) -> Result<(), PopgenError> {
        self.0 += site.counts().iter().sum::<i64>() as usize;
        self.1 += site.total_alleles() as usize;
        Ok(())
    }

    fn as_raw(&self) -> f64 {
        self.0 as f64 / self.1 as f64
    }
}

impl SiteComposable for MissingRate {
    fn try_combine(&mut self, other: &Self) -> PopgenResult<()> {
        self.0 += other.0;
        self.1 += other.1;
        Ok(())
    }
}

#[derive(Debug, Default)]
pub struct NumAlleles(usize);

impl GlobalStatistic for NumAlleles {
    fn try_add_site(&mut self, site: SiteCounts) -> Result<(), PopgenError> {
        self.0 += site.total_alleles() as usize;
        Ok(())
    }

    fn as_raw(&self) -> f64 {
        self.0 as f64
    }
}

impl SiteComposable for NumAlleles {
    fn try_combine(&mut self, other: &Self) -> PopgenResult<()> {
        self.0 += other.0;
        Ok(())
    }
}

#[derive(Debug, Default)]
pub struct NumSites(usize);

impl GlobalStatistic for NumSites {
    fn try_add_site(&mut self, _site: SiteCounts) -> Result<(), PopgenError> {
        self.0 += 1;
        Ok(())
    }

    fn as_raw(&self) -> f64 {
        self.0 as f64
    }
}

impl SiteComposable for NumSites {
    fn try_combine(&mut self, other: &Self) -> PopgenResult<()> {
        self.0 += other.0;
        Ok(())
    }
}
