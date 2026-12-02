# Three-round full-domain benchmark

Run from this directory with Node.js v24.19.0. The programs, configurations and reference logs are the ones used for the timings reported below. See [SHA-256 manifest](SHA256SUMS).

## Reproduce

Use fresh output names. The second command reruns all baseline methods. For the reported comparison, take exhaustive and five-relation timings from that run, and three-relation timings from the first command.

```
node work/xof3_sep_signature_gray_key.cjs reproduced-three.jsonl
node work/xof3_full_retry.cjs reproduced-base.jsonl
node work/xof3_sep_variant_verify.cjs reproduced-three.jsonl
node work/xof3_full_retry_verify.cjs reproduced-base.jsonl
```

The reference means are 883.91 s, 150.29 s and 38.66 s. Wall-clock measurements vary with the environment.

## Call chain

[Optimized entry](work/xof3_sep_signature_gray_key.cjs) calls its own scalar signature routine and uses the [matching module](work/xof3_factorized_signature_join.cjs) for relation coordinates and the inverse diffusion map. [Original entry](work/xof3_full_retry.cjs) also calls the [exact relation checker](work/xof3_exact_relations.cjs). Both entries call the [permutation module](work/ascon32_two_block.cjs) for the final output check.
