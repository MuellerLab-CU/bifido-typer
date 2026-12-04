# Reading the results

The report is in `results/report/popani<P>/minpos<N>/`, a folder named after
the two thresholds for presence call in `config/config.yaml`. Changing a threshold writes a new
folder and leaves the old one as it was, so two settings can never be mixed up.

**Start with `sample_summary.tsv`.** Each file below goes one level deeper, and
shares a column with the one before it, so you can always look something up:

| step | file | one row per | look it up by |
|---|---|---|---|
| 1 | [`sample_summary.tsv`](#1-sample_summarytsv) | sample | start here |
| 2 | [`hit_summary.tsv`](#2-hit_summarytsv) | sample × species | `sample` |
| 3 | [`hit_clusters.tsv`](#3-hit_clusterstsv) | sample × strain cluster | `sample`, `cluster_id` |
| 4 | [`typing_hits.parquet`](#4-typing_hitsparquet) | sample × database genome × reference | `sample`, `cluster_id` or `accession` |
| 5 | [`identical_hit_matrix.parquet`](#5-identical_hit_matrixparquet) | pair of genomes, per sample | `sample`, `accession` |
| | [`provenance.tsv`](#provenancetsv) | setting | what produced this report |

---

## Words used throughout

- **Sample**: one of the input metagenomes.
- **Database genome**: one of the
  probiotic genomes in the database, named by its accession (`GCF_…`/`GCA_…`)
  and its strain name.
- **Reference**: one genome per species that a sample's reads are mapped to:
  the 151 *Bifidobacterium* species representatives of GTDB r232. Only 25 of
  them have probiotic genomes mapped to. A species is **detected** in a sample when ZipStrain calls its reference present, from how much and how evenly the reference is covered (see
  ZipStrain's
  [`zipstrain profile` documentation](https://olmlab.github.io/ZipStrain/usermanual/#zipstrain-profile),
  options `--presence-*`). The settings used are in `provenance.tsv`.
- **Species names come from two taxonomies.** `species` names the reference,
  in GTDB's taxonomy (e.g. `Bifidobacterium animalis_B`,
  `Bifidobacterium sp959028125`).
  `species_subsp` names a probiotic genome as NCBI records it (e.g.
  `Bifidobacterium animalis subsp. lactis`). They need not match. For example: of the 93 genomes on the *B. animalis* + *B. animalis_B* references, NCBI names 72 *B. animalis* subsp. *lactis* and 21 *B. animalis* without a subspecies.
- **popANI**: population ANI, as defined by inStrain: the share, in percent, of
  compared positions where the sample and a database genome have at least one
  allele in common, minor alleles included. 100 means no position differs. See
  the [inStrain glossary](https://instrain.readthedocs.io/en/latest/overview.html#term-popANI)
  and Olm et al. 2021, *Nature Biotechnology*,
  [doi:10.1038/s41587-021-00797-0](https://doi.org/10.1038/s41587-021-00797-0).
- **Positions** (`total_positions`): how many positions of the reference could
  be compared, because both the sample and the database genome cover them. A
  high popANI over few positions is weak evidence.
- **Identical**: popANI ≥ the `popani` threshold **and** positions ≥
  `min_positions` (both in the folder name). This is the only meaning of
  "identical" anywhere in the report.
- **Called**: a database genome identical to the sample, on every reference it
  maps to.
- **Single-mapped / double-mapped**: whether a database genome maps to one
  species' reference or to two (see [double mapping](#double-mapped-genomes)).
- **Strain cluster**: called genomes that are identical to each other (see
  [why some genomes are clustered](#why-genomes-are-clustered)). Two genomes are
  linked when the database's own comparison of the pair has popANI ≥ `popani`
  **and** positions ≥ `min_positions`: the same two thresholds as a call
  (by default 99.999 and 500,000, as in the report's folder name). Two
  double-mapped genomes must pass on **both** references to be linked. Its
  kinds:
  - **singleton**: a cluster of one genome;
  - **identical**: every pair of its genomes is identical;
  - **chained**: joined through intermediates (A = B and B = C, but A and C
    do not reach the identical threshold).

**Separators inside a cell:** ` | ` between strain clusters, `, ` between the
genomes or strains of one cluster, `; ` between references (and their values,
in the same order). In database v1.0.2, no strain name contains `|` or `,`
(one contains `;`). `typing_hits.parquet` keeps its own: `;` without a space
in `present_references`.

---

## The four statuses

Each row of `hit_summary.tsv` is one sample and either one species (the genomes that map to it alone) or a pair of species (the genomes that map to both). Each row ends in exactly one of these statuses:<sup>1</sup>

| status | means |
|---|---|
| `called` | at least one database genome is identical to the sample: popANI ≥ 99.999 over ≥ 500,000 overlapping positions.<sup>2</sup> The answer is in `called_strains` and the clusters |
| `not_called` | at least one database genome overlaps the sample over ≥ 500,000 positions,<sup>2</sup> but none reaches popANI 99.999: none of the database's strains matches the one in the sample<sup>3</sup> |
| `low_evidence` | compared, but every database genome overlaps the sample over fewer than 500,000 positions.<sup>2</sup> Over so short an overlap a popANI can come out at 100 by chance, so even a popANI ≥ 99.999 does **not** qualify as a presence call<sup>4, 5</sup> |
| `untypeable` | the species was detected, but no database genome overlaps the sample over a single position: usually too few reads mapped to the reference. Does **not** qualify as a presence call<sup>5</sup> |

<sub><sup>1</sup> Each row is judged on its own genomes only: the single-mapped row of *B. animalis* on its 7  genomes, the *B. animalis* + *B. animalis_B* row on its 93. For a double-mapped row, "overlaps" and "identical" each mean on **both** references.</sub>

<sub><sup>2</sup> The overlap is the positions covered ≥ 5× in both the sample and the database genome (`total_positions` in `typing_hits.parquet`). 99.999 and 500,000 are the defaults (`popani` and `min_positions` in `config/config.yaml`); the values a report used are in its folder name.</sub>

<sub><sup>3</sup> A double-mapped genome can be identical to the sample on one of its two references and not on the other. It is not called, so `hit_summary.tsv` does not count it. `typing_hits.parquet` shows it: `identical` = `true`, `counts` = `false`, and `not_counted_because` says why.</sub>

<sub><sup>4</sup> `min_positions` can be lowered to type thinner samples, with caution: at popANI 99.999, 500,000 positions allow at most 5 differences, 100,000 allow 1, and `run` refuses anything lower. The shorter the overlap, the easier a 100% by chance.</sub>

<sub><sup>5</sup> Why a detected species can still be `low_evidence` or `untypeable`: detection and comparison ask for different coverage. With database v1.0.2's settings, a reference is detected at a mean coverage as low as 0.1×, but the overlap counts only positions covered ≥ 5×. A species at 0.5× is detected, yet has few such positions (`low_evidence`) or none (`untypeable`).</sub>

## 1. `sample_summary.tsv`

One row per sample: was it profiled, how did each detected species end, and
how many strain clusters were called.

| column | meaning |
|---|---|
| `sample` | the sample's name, from `config/samples.tsv` |
| `profile_outcome` | `profiled`, or `no_reads_mapped` (no read mapped to any reference: nothing else to report) |
| `mapped_reads` | reads mapped to the 151 references |
| `species_detected` | rows this sample has in `hit_summary.tsv`: each species, and each double-mapped pair, counted once |
| `species_called`, `species_not_called`, `species_low_evidence`, `species_untypeable` | how many of those rows ended in each status; they add up to `species_detected` |
| `strain_clusters` | strain clusters called |
| `strain_clusters_single_mapped`, `strain_clusters_double_mapped` | of those clusters, made of single-mapped or double-mapped genomes; they add up to `strain_clusters` |
| `strain_clusters_by_species` | how many strain clusters per species (`; `), e.g. `Bifidobacterium animalis + Bifidobacterium animalis_B: 1; Bifidobacterium infantis: 2` |

**Next:** to see *which* strains were called in a sample, open
`hit_summary.tsv` and keep the rows whose `sample` is that sample's name:
one row per species or double-mapped pair, with the strains in
`called_strains`.

## 2. `hit_summary.tsv`

One row per sample × detected species, for the genomes that map to that species
alone; and one row per sample × detected pair of species, for the genomes that
map to both (see [double-mapped genomes](#double-mapped-genomes)). A species
that was not detected has no row.

| column | meaning |
|---|---|
| `sample`, `species` | which sample; the species, or `A + B` for a double-mapped pair |
| `mapped_to` | `single` or `double` |
| `group_ids`, `references` | the database species group(s) and reference genome(s) compared on |
| `status` | one of the four statuses above |
| `coverage`, `breadth`, `5x_cov_sites` | how well the sample covers each reference: mean depth, fraction covered, positions covered ≥ 5× (two values for a double row, in the order of `references`) |
| `genomes` | database genomes in this row (single-mapped to this species, or double-mapped to this pair) |
| `genomes_compared` | of those, compared over at least one position (on both references, for a double row) |
| `n_called` | of those, called: identical to the sample (on both references, for a double row) |
| `n_clusters` | strain clusters they form |
| `cluster_ids` | those clusters (` \| `), highest popANI to the sample first: look them up in step 3 |
| `called_hits`, `called_strains` | the called genomes' accessions and strain names: clusters separated by ` \| `, in the order of `cluster_ids`; genomes within a cluster by `, `, in the order of the cluster's `members` |

Example: `called_strains` = `DS25_23, JCM 1254, ICIS-504, DS30_23 | BB11` is two
clusters: four genomes too close to each other to tell apart, and BB11 alone.

**Next:** to see how a cluster holds together, take one of the row's
`cluster_ids` and find the row with that `sample` and `cluster_id` in
`hit_clusters.tsv`. To see every genome behind the row and how close each
came (why a species was `not_called` or `low_evidence`), filter
`typing_hits.parquet` on the same `sample` and on `present_references` holding
the row's `references`, and sort by `genome_ani`. `present_references` lists
them alphabetically, joined by `;` without a space: the row
`GCF_000260715.1; GCA_004154635.1` is `GCA_004154635.1;GCF_000260715.1` there.
Filtering on the group alone would also bring in the double-mapped genomes of
that reference, which belong to another row. A double-mapped genome has one
row per reference; it is judged on the lower of its two popANIs.

## 3. `hit_clusters.tsv`

One row per sample × strain cluster. Only called genomes are in clusters.

| column | meaning |
|---|---|
| `sample` | the sample |
| `cluster_id` | the cluster's name: its smallest accession (see [why genomes are clustered](#why-genomes-are-clustered)) |
| `species`, `mapped_to`, `references` | as in step 2 |
| `cluster_type` | `singleton`, `identical` or `chained` |
| `n_members` | called genomes in the cluster |
| `members`, `member_strains` | their accessions and strain names (`, `), in the same order: highest popANI to the sample first, then by accession |
| `best_popani` | the highest popANI to the sample among the members (for a double-mapped genome, the lower of its two popANIs) |
| `lowest_pairwise_popani` | the lowest popANI the database measured between two members; `NA` for a singleton |
| `n_pairs_not_identical` | member pairs below the threshold; 0 unless chained |
| `pair_lowest_popani` | the two members furthest apart (`, `), if chained |
| `n_linked_not_called`, `linked_not_called` | database genomes identical to a member but not called in this sample, each as `accession strain (popANI to the sample)`, separated by `, `: for example `GCF_000277345.1 Bi-07 (99.998985)`, just below the threshold. Worth a look before concluding the sample does not carry them |

**Next:** to see each member's own comparison with the sample (popANI,
positions, and why a genome was or was not counted), filter
`typing_hits.parquet` on the same `sample` and `cluster_id`. To see the
genome-against-genome distances that joined the cluster, filter
`identical_hit_matrix.parquet` on the same `sample` and the members' accessions.

## 4. `typing_hits.parquet`

Every comparison of a sample with a database genome that ZipStrain returned,
one row each. A double-mapped genome has one row per reference. This is where every exception is explained (`not_counted_because`), and the table to filter and
analyse. Open it with `pandas.read_parquet` (Python) or `arrow::read_parquet`
(R).

| column | meaning |
|---|---|
| `sample`, `group_id` | which sample and species group (reference) |
| `rank` | 1 = highest popANI within this sample × group |
| `accession`, `species_subsp`, `strain_name` | the database genome |
| `member` | its name inside the database's comparison store |
| `genome` | the reference the comparison was made on |
| `genome_ani` | popANI |
| `total_positions` | positions compared |
| `share_allele_pos` | positions sharing an allele (popANI = this / `total_positions` × 100) |
| `max_identical_stretch` | the longest run of consecutive identical positions |
| `identical` | meets both thresholds on this reference |
| `low_evidence` | fewer positions than `min_positions` |
| `present_references`, `n_present`, `double_mapped` | the reference(s) this genome maps to |
| `counts` | called: identical here, and on its other reference too if double-mapped |
| `not_counted_because` | why an identical genome was not called, e.g. `not identical in GCA_004154635_1` (identical on one reference only) or `sample not in …` (the other reference was not detected) |
| `cluster_id` | its strain cluster in step 3, if called |

## 5. `identical_hit_matrix.parquet`

The evidence behind the clusters, per sample × species group with two or more
genomes to show: the called genomes, plus the database genomes linked to them
but not called in this sample (the `linked_not_called` of step 3). It lists
every pair of those genomes, so it grows fast (about 4,300 rows for one sample
carrying a *B. animalis* subsp. *lactis* strain): it is a parquet file, opened
like `typing_hits.parquet`. Two kinds of row:

- **`a_kind` = sample**: the sample against each genome (popANI from the sample's reads).
- **`a_kind` = member**: two database genomes against each other (popANI the
  database measured from simulated reads); `edge` = `true` when the pair is
  identical, which is what joins a cluster.

The two kinds are measured differently: compare rows within a kind, not across.

| column | meaning |
|---|---|
| `sample`, `group_id` | which sample and species group |
| `a`, `b`, `a_kind`, `b_kind` | the two genomes of the pair (or the sample and a genome) |
| `a_called`, `b_called` | whether each was called in this sample (`a_called` is empty on sample rows) |
| `genome_ani`, `total_positions` | popANI and positions for the pair |
| `edge` | the pair is identical (member rows only; empty on sample rows) |

## `provenance.tsv`

What produced this report, as `key`–`value` rows: the bifido-typer version and
workflow commit, the database (path, version, checksum), the zipstrain
versions, both thresholds, the profiling and presence settings, and when it
was written. Keep it with any result you share.


## Double-mapped genomes

When the database was built
([probiotics-zipstrain-db](https://github.com/MuellerLab-CU/probiotics-zipstrain-db)),
reads were simulated from each probiotic genome, then mapped to the references
and called present exactly as the input samples' reads are. For most genomes,
**one** reference is called present. For some, **two** are, usually two
closely related species: these genomes are **double-mapped**.

**Which double-mapped genomes are kept, and which are excluded.** When a
sample shows both references of a pair, the report needs to know whether that
comes from one double-mapped probiotic, or from two different probiotics in the
same sample, one on each reference.

- **Kept:** at least one of the two references has no probiotic that maps to
  it alone. Reads on that reference can then only come from the double-mapped
  genomes, so seeing both references points to them. Five pairs in v1.0.2, for
  example *B. animalis* + *B. animalis_B*: no probiotic maps to
  *B. animalis_B* alone.
- **Excluded:** both references also have probiotics that map to them alone. A
  sample showing both could then just as well carry two different probiotics,
  one on each reference, so the double-mapped genomes cannot be told apart from
  that and are left out of the database. One pair in v1.0.2: *B. longum* +
  *B. infantis* (2 genomes).

**Double-mapped genomes in database v1.0.2** (from the database's
`tables/double_mapping_report.tsv`):

| references | species | genomes | |
|---|---|---|---|
| GCF_000260715.1 + GCA_004154635.1 | B. animalis + B. animalis_B | 93 | kept |
| GCF_001025215.1 + GCA_959028125.1 | B. pseudocatenulatum + B. sp959028125 | 16 | kept |
| GCF_000010425.1 + GCF_959020145.1 | B. adolescentis + B. sp959020145 | 12 | kept |
| GCF_000741295.1 + GCF_004155535.1 | B. globosum + B. pseudolongum_C | 2 | kept |
| GCF_000741455.1 + GCF_046939615.1 | B. thermacidophilum + B. thermophilum | 1 | kept |
| GCF_000196555.1 + GCF_000269965.1 | B. longum + B. infantis | 2 | excluded |

The 124 kept genomes are part of the database's 808; the 2 excluded are not.
For example,
*B. animalis* has 7 genomes that map to it alone and 93 that map to it and to
*B. animalis_B*: the two kinds are reported in different rows.

A double-mapped genome is compared with the sample on **both** references, and
it is called only if it is identical on **both**. A match on one reference
alone is partial and is not counted as evidence.

In the report, double-mapped genomes get their own row in `hit_summary.tsv`,
named after both species (e.g.
`Bifidobacterium animalis + Bifidobacterium animalis_B`), separate from the
genomes that map to one species only. A double-mapped row exists only when **both** references are detected in the sample.

**A detected species can have no row in `hit_summary.tsv`: check
`typing_hits.parquet`.** This happens when all of a species' genomes are
double-mapped and the other species of the pair was not detected. For example,
every genome on the *B. animalis_B* reference also maps to *B. animalis*. A
sample with *B. animalis_B* but no *B. animalis* has no single-mapped row for
it (no genome maps to *B. animalis_B* alone) and no double-mapped row
(*B. animalis* is missing). Its comparisons are in `typing_hits.parquet`, with
`not_counted_because` = `sample not in …`.



---

## Why genomes are clustered

The database's genomes were retrieved from NCBI,
and some of them are indistinguishable from each other at the identical
threshold. A sample that matches one of them often matches several, so one
strain in a sample can call many genomes.

The report therefore groups each sample's called genomes into **strain
clusters**: called genomes that are identical to each other (by single
linkage) in the database's own genome-against-genome comparisons, at the same
thresholds. When the sample matches one of them,
it matches them all, so the report cannot say which one the sample carries,
and gives them together. For example, `DS25_23, JCM 1254, ICIS-504, DS30_23` is
one cluster: four database genomes, one strain in the sample.

- Only called genomes are clustered, so a cluster never holds a
  double-mapped genome identical on one reference only.
- A cluster is everything linked by identical pairs (single linkage), so it
  can be **chained**: A = B and B = C, while A and C just miss the threshold.
  `cluster_type` and `lowest_pairwise_popani` show this.
- `cluster_id` is the cluster's smallest accession, the same in every sample.
  Its members depend on what each sample called, so the same `cluster_id` can
  hold different members in two samples.
