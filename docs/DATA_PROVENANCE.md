# Data provenance

## Upstream boundary

The candidate set is an input produced by a prior comparative-genomics stage. The PPI workflow records the supplied orthogroup representative, accession, WBGene identifier, and mapping fields but does not claim to have generated the upstream orthogroups.

## Required provenance fields

Every scientific run should record:

- candidate-set provider, selection scope, authorization status, freeze date, and SHA-256;
- orthogroup-representative mapping source, construction method, freeze date, and SHA-256;
- BioGRID organism, release, download URL, download date, and SHA-256;
- GAF provider, format, generation date, release date, and SHA-256;
- ontology release and SHA-256;
- WormBase release or response timestamp and endpoint;
- OrthoDB release and endpoint;
- Bgee file release or server modification date and download timestamp;
- InterPro release or API timestamp;
- literature evidence with persistent identifier and consultation date.

## Record provenance

Repeated BioGRID rows are collapsed only for topology. Each output edge retains the contributing interaction IDs, experimental systems, evidence types, publications, throughput categories, and number of records. Physical and genetic contributions therefore remain traceable after deduplication.

## Snapshot policy

Database updates require a new run label and new checksums. A current endpoint must not silently replace a dated scientific snapshot. Absence of a response or annotation is recorded as missing evidence, not evidence of biological absence.
