# Resource Description

The below statements are from using the [default parameters](workflows/config/config_schema.yml).

## Populations

AFR, AMR, EAS, SAS, NFE

## Index database and FASTA files

The `HGDP_haplotype` and `gnomAD_variant` data is merged and position-sorted.
The 25bp sequence context around each haplotype/variant is obtained from the GRCh38 reference genome and exported to FASTA.
An accompanying DuckDB index database contains all of the input haplotypes/variants, their population AFs, and for haplotypes, the empirical AF and AC.

The FASTA files are intended to be used with tools for guide design and off-target nomination that already accept reference sequences in FASTA format.
Each FASTA file has a `samtools faidx` index (`.fasta.fai`) beside it, because such tools usually fetch sequences by name.

### `sequences` table columns

The primary table in the DuckDB index is the `sequences` table, which has one row per haplotype or single variant.

| Column | Description |
|---|---|
| `sequence_id` | Unique identifier of the form `DR-{version}-{index}`. `index` is the global row number assigned in genomic-position order across all contigs. |
| `sequence` | Sequence string for the haplotype/variant, with `window_size` bp of flanking reference context on each side. |
| `sequence_length` | Length of `sequence` in bases. |
| `n_variants` | Number of component variants in this row (`1` for `gnomAD_variant`, `>= 2` for `HGDP_haplotype`). |
| `contig` | Reference contig (e.g. `chr1`). |
| `start` | 0-based inclusive start of `sequence` on `contig`: `(first_variant_position − 1) − window_size`. |
| `end` | 0-based exclusive end of `sequence` on `contig`: `(last_variant_position − 1 + length(ref_allele)) + window_size`. |
| `source` | `HGDP_haplotype` or `gnomAD_variant`. |
| `max_pop` | Population code with the highest empirical AF for this haplotype/variant. |
| `popmax_empirical_AF` | For `HGDP_haplotype`: empirical AF of the haplotype in `max_pop` from observed phased genotypes. For `gnomAD_variant`: the gnomAD AF in `max_pop`. |
| `popmax_empirical_AC` | Allele count corresponding to `popmax_empirical_AF`. |
| `popmax_estimated_gnomad_AF` | For `HGDP_haplotype`: `popmax_fraction_phased × min(gnomAD_AF[component, max_pop])` over the component variants — i.e. the phase ratio scaled onto the haplotype's gnomAD frequency ceiling in `max_pop` (see `estimated_gnomAD_haplotype_AF_{POP}` for why this `min`-over-gnomAD component can differ from `fraction_phased`'s local-rarest anchor). For `gnomAD_variant`: the gnomAD AF in `max_pop`. Equivalent to `estimated_gnomAD_haplotype_AF_{max_pop}`. |
| `popmax_fraction_phased` | For `HGDP_haplotype`: phase ratio, a proportion in `[0, 1]` — the share of chromosomes carrying the rarest-frequency component variant (rarest by local HGDP+1KG AF) that also carry the full haplotype, computed from counts as `popmax_empirical_AC / AC[rarest-frequency component, max_pop]`. `1.0` for `gnomAD_variant`. Equivalent to `fraction_phased_{max_pop}`. |
| `variants` | Comma-separated list of component variants in `chr:pos:ref:alt` form, in the order they appear in the haplotype. |
| `gnomAD_AF_{POP}` | One column per configured population (e.g. `gnomAD_AF_AFR`). Comma-separated per-component gnomAD AFs in that population, in the same order as `variants`, formatted to 5 decimal places. |
| `empirical_AC_{POP}` | One column per pop in `joint_pops_legend`. For `HGDP_haplotype`: count of chromosomes carrying the haplotype in that pop (haplotype-level). For `gnomAD_variant`: the gnomAD AC for that variant in that pop (variant-level). Missing if the pop has no source data for this row. |
| `empirical_AF_{POP}` | For `HGDP_haplotype`: empirical AF of the haplotype in that pop, derived from `empirical_AC_{POP}` and the min AN over component variants. For `gnomAD_variant`: the gnomAD AF for that variant in that pop. Missing if AN is 0 or the pop has no source data. |
| `fraction_phased_{POP}` | Per-pop phase ratio, a proportion in `[0, 1]`: `empirical_AC_{POP} / AC[rarest-frequency component, POP]` — haplotype carrier count over the carrier count of the rarest-frequency component variant in that pop (rarest by *local* HGDP+1KG AF). Computing it from counts (rather than `empirical_AF / min(local AF)`) keeps it `<= 1` when component call rates (AN) differ. `1.0` for `gnomAD_variant` rows. Uses *that pop's own* counts (not `max_pop`'s). |
| `estimated_gnomAD_haplotype_AF_{POP}` | Per-pop projection: `fraction_phased_{POP} × min(gnomAD_AF[component, POP])`. The `min` is over the components' *gnomAD* AFs: the haplotype's rarest component in gnomAD, not necessarily the rarest-by-local-AF component that anchors `fraction_phased_{POP}`. That gnomAD min is the haplotype's frequency ceiling (it is no more common than its rarest component), and `fraction_phased` scales it by the observed local phasing. Equals `empirical_AF_{POP}` for `gnomAD_variant` rows. |
| `haplotype_filter` | VCF-style compatibility flag. `PASS` for `gnomAD_variant` rows and for `HGDP_haplotype` rows whose component variants do not overlap; otherwise the `;`-joined reason(s) the haplotype is incompatible (e.g. `snp_in_deletion`, `insertion_in_deletion`, `overlapping_deletions`, or a `same_position_*` reason such as `same_position_deletion` or `same_position_reciprocal_insertion_deletion`). Incompatible haplotypes are component variants that cannot co-occur on one chromosome — e.g. upstream phasing artifacts at tandem repeats — and are flagged rather than dropped. A SNP at the same position as the anchor position of an indel composes to a well-defined haplotype and stays `PASS`. The flag set also carries `end_extends_past_rightmost_variant` when an earlier, longer-reference variant reaches past the rightmost one, so the window `end` is larger than a rightmost-variant-only calculation. |

The DuckDB file also contains six single-row metadata tables.
`window_size` stores the flanking context size used.
Three JSON-encoded ordered population legends are `haplotype_pops_legend`, `variant_pops_legend`, and the merged `joint_pops_legend`.
The `empirical_AC_{POP}` and `empirical_AF_{POP}` columns reference `joint_pops_legend`.
`annotation_af_prefix` stores the annotation-AF column prefix, `gnomAD` for the gnomAD-built index.
`VERSION` stores the version identifier.

A gnomAD-built index also has a `haplotype_build_parameters` table, with one row per haplotype contig, keyed by `contig` (empty when no contig has haplotypes).
Its other columns are `variant_freq_threshold`, `haplotype_freq_threshold`, `haplotype_window_size`, `min_call_rate`, and `sites_freq_threshold`: the `compute_haplotypes` parameters that built that contig.
`sites_freq_threshold` is the `extract_gnomad_afs` pre-filter on the input sites table. It raises only the any-population gate: a variant needs AF at least the larger of it and `variant_freq_threshold` in some population, while per-population carriers are still gated by `variant_freq_threshold` alone.
It is NULL when the sites table did not record it or the haplotype table was built before it was recorded.
The workflow passes `hgdp_1kg_min_pop_variant_allele_freq` to both, so a NULL or lower `sites_freq_threshold` does not mean a looser build.
`haplotype_window_size` is the adjacency gap for forming haplotypes, not the flanking-context `window_size` above, although the workflow uses one value for both.
`min_call_rate` is NULL where the call-rate filter did not run, and every parameter is NULL for a haplotype table built before the parameters were recorded.
`append_contig_to_duckdb_index` refuses a contig whose recorded haplotype build parameters differ from those stored at init; it does not detect other changes to the inputs.

It also has a `variant_build_parameters` table, with one row per contig, keyed by `contig`.
Its other columns are `gnomad_version`, `freq_threshold`, and `apply_filters`: the `extract_gnomad_single_afs` parameters that built that contig's single-variant track.
Every parameter is NULL for a sites table built before the parameters were recorded.
`init_duckdb_index` requires the recorded values to agree across contigs; a NULL row does not conflict with a recorded one.
`append_contig_to_duckdb_index` refuses a contig whose recorded variant build parameters differ from those stored at init; it does not detect other changes to the inputs.

## HGDP_haplotype

Haplotypes are derived from the [gnomAD 3.1.2 HGDP+1KG individual-level phased genotypes](https://gnomad.broadinstitute.org/news/2021-10-gnomad-v3-1-2-minor-release/).
chrY non-PAR haplotypes come from the unphased chrY release VCF and cover `XY` males only; the genotypes are haploid, so they need no phasing.

> [!IMPORTANT]
> **Sample-input assumption: sex-aneuploid samples must not have an assigned population.**
> The haplotype computation assumes all samples that survive the population filter have either an `XX` or `XY` karyotype, so that the chrX and chrY non-PAR ploidy correction (males treated as haploid) is well-defined. chrY non-PAR is fully haploid and keeps `XY` males only (`XX` females carry no chrY genotypes); the gnomAD 3.1.2 chrY release VCF has no variant records in the pseudoautosomal (PAR) regions, so no chrY variant reaching this step is pseudoautosomal. This invariant is enforced indirectly: samples are kept only when their `gnomad_population_inference.pop` is in the configured set of populations, and the gnomAD 3.1.2 HGDP+1KG sample-meta source declines to assign a population to any sex-aneuploid sample (`X`, `XXY`, `XYY`, `ambiguous`) — their PCA-based pop inference is unreliable on non-diploid sex karyotypes. Aneuploid samples therefore have `pop = None` upstream and get dropped by the population filter before the chrX/chrY correction runs.
>
> If you point the workflow at a different sample-metadata source that *does* assign populations to aneuploid samples, those samples will pass the population filter and their genotypes will be fed into the chrX/chrY non-PAR correction with incorrect ploidy assumptions. The pipeline does not currently check for this; users supplying custom sample metadata are responsible for filtering aneuploid samples upstream.

- Individuals are annotated with continental ancestry using [gnomAD labels](https://gnomad.broadinstitute.org/data).
- Only variants in the HGDP+1KG subset of gnomAD 3.1.2 are considered for inclusion. For the autosomes and chrX this is because variants only present in the full genomes dataset have no associated phased genotypes; chrY genotypes come from the HGDP+1KG chrY release VCF.
- Variants with less than 0.5%AF in the full gnomAD 3.1.2 genomes (n=76,156) dataset in all of the populations are removed.
- chrY non-PAR variants where too few `XY` males in the configured `hgdp_1kg_populations` have a genotype call are removed (`hgdp_1kg_min_chry_call_rate`, default 80%; `null` turns the filter off), because chrY genotypes are unimputed and missing calls inflate the local AF.
  A change to the population set therefore changes which chrY variants are kept.
  The call rate pools all `XY` males, so one population can still have few calls at a kept variant.
  chrY empirical AFs come from fewer samples than on the other contigs (about 240 to 545 `XY` males per population, before missing calls), so they are noisier.
- Haplotypes are formed by grouping each sample's phased (or haploid, on chrY non-PAR) alt-carrier variants into adjacency blocks (consecutive variants within `sequence_window_size` = 25bp of one another) and counting how often each two-or-more-variant sub-haplotype recurs across samples. The algorithm, and its rewrite from DivRef 1.1's two-pass window binning, is described in [Improving haplotype computation](docs/blog.md#improving-haplotype-computation).
- For each haplotype a per-population empirical AF, phase ratio (`fraction_phased`), and `estimated_gnomad_AF` are computed; `max_pop` is the population with the highest empirical AF, and haplotypes whose `estimated_gnomad_AF` is < 0.5% are removed. See [Estimating gnomAD allele frequency for a haplotype](docs/blog.md#estimating-gnomad-allele-frequency-for-a-haplotype) for the full calculation and filtering.

**Note** Given the sample size of the HGDP+1KG phased genotypes dataset, there is limited power to detect haplotypes under 1%.
We have included haplotypes discovered between 0.5% and 1%, but would expect to find more haplotypes in that frequency range with a larger dataset.

## gnomAD_variant

gnomAD variants are derived from the [gnomAD 4.1 joint exomes+genomes sites](https://gnomad.broadinstitute.org/news/2024-04-gnomad-v4-1/).

- Genotypes at variants with less than 0.5% AF in all of the populations are removed.

## Building from a wide variant TSV (no Hail)

`workflows/generate_divref_from_tsv.smk` builds the same resource from a documented
single-variant TSV, with pure Python and no Hail or Spark.
Use it when you already have per-population allele frequencies for one source and do not need
the haplotype track.
The `divref create-duckdb-from-tsv` tool reads the TSV and a small `source_meta.yml` sidecar and
writes the DuckDB index.
The workflow then runs `divref create-divref-fasta` to write the per-chromosome FASTA files from
that index, and `samtools faidx` to index each one.

### Input TSV

The variant TSV is tab-delimited with one row per variant and these columns:

| Column | Description |
|---|---|
| `contig` | Reference contig (e.g. `chr1`). |
| `pos` | 1-based variant position. |
| `ref` | Reference allele. |
| `alt` | Alternate allele. |
| `AC_{pop}` | Allele count in each population. One column per population. |
| `AF_{pop}` | Allele frequency in each population. One column per population. |

A blank `AC_{pop}` or `AF_{pop}` cell means the source has no data for that population on that row.
Extra columns that are not `AC_`/`AF_` (for example `rsid`) are allowed and ignored. An `AC_`/`AF_`
column naming a population that is not in the `source_meta.yml` legend is rejected.

### `source_meta.yml` sidecar

The sidecar names the source and its population legend:

| Key | Description |
|---|---|
| `source_name` | Source identifier. Must match `^[A-Za-z][A-Za-z0-9_]*$`. Used as the prefix on this source's annotation columns and stored in the `annotation_af_prefix` metadata table. |
| `version` | Version identifier baked into `sequence_id` (`DR-{version}-{index}`). |
| `reference_genome` | Reference genome name (e.g. `GRCh38`). |
| `populations` | Ordered list of population codes, matching the `AC_{pop}` / `AF_{pop}` columns. |

### Output index

The `sequences` table has the same schema as the [`sequences` table columns](#sequences-table-columns)
above, with two differences.

- The annotation columns carry the `source_name` prefix instead of `gnomAD`:
  `{source_name}_AF_{pop}`, `estimated_{source_name}_haplotype_AF_{pop}`, and
  `popmax_estimated_{source_name}_AF`.
  The `annotation_af_prefix` metadata table stores `source_name`, so downstream tools such as
  `remap-divref` read the prefix from the index.
- Every row is a single variant.
  `n_variants` is `1`, `source` is `source_name`, `haplotype_filter` is `PASS`, and
  `popmax_fraction_phased` is `1.0`.
  The `empirical_AC_{pop}` / `empirical_AF_{pop}` columns are the source allele counts and
  frequencies, and each `estimated_{source_name}_haplotype_AF_{pop}` equals the source AF,
  because no haplotypes are formed.
