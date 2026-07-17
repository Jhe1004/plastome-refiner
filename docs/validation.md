# Validation

## Study data

The workflow was developed with three *Rhododendron micranthum* libraries and one *R. mucronulatum* library for which GetOrganelle retained 13-16 principal path scaffolds. Reference-guided placement, read-consensus filling, and local bridge evaluation produced one candidate sequence per library, 180,505-201,397 bp long. One candidate contained no unresolved bases; the other three retained 2-4 `N` bases in intergenic regions. Reads from the corresponding sample covered the full length of every candidate.

A structurally incompatible reference served as a negative control. Under that condition, the output retained 1,218-7,986 unresolved bases, showing that completion was not obtained simply by copying reference sequence into unsupported positions.

## Simulated reference errors

Five trials introduced 1,000 single-base errors into the reference before refinement. Across 5,000 introduced errors, 0.06% remained in the final candidates. This test evaluates resistance to reference-base copying; it does not test large rearrangements or alternative repeat configurations.

## Public-data reproduction

The workflow was also applied to public short reads from *Rhododendron delavayi* (SRR11059939). It recovered one 202,169 bp sequence without unresolved or non-ACGT characters. The best full-length alignment to the long-read plastome from the same specimen (MN711645.4) covered both sequences completely and had 99.986% nucleotide identity. Seven read-conflict positions remained ambiguous in the mapping-based validation.

## Known limitations

- The reference should be structurally compatible with the target plastome.
- Paired short reads may not assign repeat copies uniquely.
- An N-free candidate is not evidence that every long-repeat junction has been observed directly.
- Annotation and biological interpretation remain separate downstream steps.

These results document the behavior of version 0.2.0 on the data used during development. They should not be interpreted as a universal accuracy estimate for all plastome structures, library types, or reference distances.
