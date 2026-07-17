# Algorithm

## Scope

`plastome-refiner` addresses a specific failure mode: GetOrganelle recovers plastome sequence but does not produce a single unambiguous circular path. The method places those paths in the coordinate system of a structurally compatible reference and then replaces unresolved positions only when sample-derived sequence evidence is available.

## 1. Scaffold placement

The complete reference is doubled end to end so that scaffolds crossing the selected linearization point can align continuously. BLAST+ alignments are filtered by identity and length. Accepted scaffold bases are projected onto one reference-length coordinate system, including reverse-complement placements. Conflicting scaffold calls remain unresolved rather than being forced to the reference base.

## 2. Read consensus

Paired reads are mapped to the reference-coordinate draft with minimap2 or BWA. At each position, a base is callable only when coverage reaches `--min-depth` and the major allele frequency reaches `--min-majority`. Scaffold bases take precedence. Read-consensus bases fill only positions left unresolved by scaffold placement.

Whole-genome or genome-skimming libraries are prefiltered by default. Canonical evidence is collected as k-mers from the circularized reference and GetOrganelle scaffolds, including reverse complements. A read pair is retained when either mate contains a matching k-mer. The complete library is used automatically when fewer than `--prefilter-min-pairs` pairs are retained.

## 3. Local gap bridging

For each remaining run of `N`, the program extracts left and right flanks and selects read pairs sharing flank k-mers. SPAdes can assemble these reads locally. Original GetOrganelle scaffolds, SPAdes contigs, and user-supplied contigs are then searched for sequences that anchor both sides of the same gap in a consistent orientation.

A bridge is accepted only when:

- both gap flanks align to the same contig and strand;
- each alignment passes the identity and length thresholds;
- each alignment reaches the gap-proximal anchor window;
- the inferred bridge length is compatible with the unresolved interval;
- any inferred overlap deletion is explicitly allowed and within its limit.

The program retains every candidate and the selected bridge in tabular output, allowing the decision to be audited.

## 4. Final validation

After bridge rounds finish, reads are mapped to the candidate sequence. Callable bases may fill remaining `N` positions. A second final mapping reports covered positions, callable positions, ambiguous positions, depth statistics, unresolved bases, and non-ACGT characters.

## Claim boundary

The output is a reference-guided candidate supported by short-read and scaffold evidence. A complete sequence does not establish a unique circular arrangement when repeats exceed the span of the read pairs. Structural claims across such repeats require long reads, PCR products spanning the junction, or equivalent independent evidence.
