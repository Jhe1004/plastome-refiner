# Toy example

`make_toy_data.py` creates a deterministic 1,200 bp circular reference, two scaffolds separated by one 160 bp gap, and paired reads that span the gap. The generated files contain no biological sequence and are safe to commit or redistribute.

```bash
python examples/make_toy_data.py --outdir toy_data

plastome-refiner run \
  --reference toy_data/reference.fasta \
  --scaffolds toy_data/scaffolds.fasta \
  --reads1 toy_data/reads_R1.fastq.gz \
  --reads2 toy_data/reads_R2.fastq.gz \
  --sample toy_plastome \
  --outdir toy_run \
  --threads 2 \
  --min-scaffold-len 200 \
  --prefilter-min-pairs 1 \
  --skip-spades
```

The expected final sequence has length 1,200 bp and no `N` bases. This example checks installation and the main command path; it is not a biological benchmark.
