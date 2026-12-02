# Ascon-32 verification experiment

**Current paper benchmark:** [Three-round full-domain benchmark](full-domain/README.md). The rest of this page describes the earlier experiment only.

Requires Node.js v24.19.0. Both commands below run from this directory and use Node.js built-ins. The second command runs two rounds of five targets across all three search methods. Choose a fresh output name if rerunning.

```sh
node ascon32_transposed_lookup_bitplanes.cjs
node ascon32_node_mask_benchmark.cjs reproduced-results.json
```

## Benchmark

[Benchmark driver](ascon32_node_mask_benchmark.cjs#L4) imports [search routines](ascon32_transposed_lookup_bitplanes.cjs#L445) and the [reference hit/count data](ascon32_five_targets_quadratic_results.json). The methods share the fixed prefix, target order, candidate order and exact output-word verifier. The entry's assertions compare the first hit and verification count to the reference entry for each method and target.

[Original measurements](ascon32_node_mask_results.json) record means of 26.963 s, 3.812 s and 1.557 s. [Prefix enumeration record](ascon32_prefix_enumerate_2p26.json) documents the setup carried out before timing.

## Source provenance

The three programs and three JSON files are independent copies of the same sources and were checked against each other by SHA-256.

The separate-folder reproduction ran both commands with exit code 0. The self-test checked ordered candidate lists for both match modes on all five targets using nine gray assignments per target. The benchmark passed all 30 hit and count checks. The replay means were 25.910 s, 3.830 s and 1.552 s.

See [search routines](README-search.md) and [permutation routines](README-permutation.md) for the call chain.
