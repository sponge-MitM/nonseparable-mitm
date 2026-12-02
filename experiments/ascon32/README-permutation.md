# Permutation routines

The search module [imports the permutation source](ascon32_transposed_lookup_bitplanes.cjs#L5). The [prefix function](ascon32_two_block.cjs#L75) computes the fixed chaining state from the fixed IV and the selected first message word. The shared candidate verifier is followed by the reference permutation on a reported hit, which independently checks that the match predicates lead to the correct full output word.

| Function | Call sites |
|---|---|
| prefix | Search 17, 186 |
| round, absorb, permute | Search 25, 171, 173, 187, 371, 435, 463, 481. Permutation 26, 28, 77, 95, 102 |
| delta, wordMasks, thirdInput | Search 12, 27-29, 33, 171, 209, 234, 456, 463 |
| hex | Search 372, 378, 436, 442, 482, 486 |
| substitute, rotate, L0-L4 | Permutation 11-15, 23-24, 33-34, 46 |
| path, xor5, outputAfterFirst, discover, union | Standalone discovery path only. Permutation 53, 84, 97, 99, 117 |

The standalone discovery path is retained as part of the original source file and is outside the timed benchmark.
