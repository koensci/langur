//! GTF2.2 gene annotation loader and optional BAM / splice-junction table supplementation.

pub mod bam;
pub mod gtf;
pub mod sj;

pub use bam::BamSupplementOptions;
pub use gtf::{load_gtf_file, load_gtf_reader, GtfOptions, RefGene, RefSet, RefTx};
pub use sj::{supplement_refset_from_sj, SjFormat, SjSupplementOptions};
