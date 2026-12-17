//! High-throughput FASTQ (`zlib-ng`) streaming, parallel RFC 1952 multi-member
//! gzip output writers (`.psi.gz`, `.tpm.gz`, `.jnc.gz`, `.map.gz`), SAM output,
//! and end-to-end `quantify_sample` / `--batch` pipeline orchestration.

pub mod fasta;
pub mod fastq;
pub mod pipeline;
pub mod writers;

pub use fasta::{FastaRecord, StreamingFastaReader};
pub use fastq::{
    FastqBatchReader, FastqChunk, FastqReader, FastqRec, PairedFastqBatchReader, PairedFastqReader,
    PairedSeqChunk, SeqChunk,
};
pub use pipeline::{
    finish_quant_from_counts, probe_strand_and_adapters_paired,
    probe_strand_and_adapters_paired_with_counts, probe_strand_and_adapters_single,
    probe_strand_and_adapters_single_with_counts, quantify_batch_manifest,
    quantify_batch_manifest_with_qc, quantify_sample, quantify_sample_with_apa,
    quantify_sample_with_apa_and_db, record_paired_outcome_into_shard,
    record_single_outcome_into_shard, QuantConfig, QuantSummary,
};
pub use writers::{
    write_gene_tpm_gz, write_gene_tpm_gz_with_compression, write_isoform_tpm_gz,
    write_isoform_tpm_gz_with_compression, write_jnc_gz, write_jnc_gz_with_compression,
    write_map_gz, write_map_gz_with_compression, write_psi_gz, write_psi_gz_with_compression,
};
