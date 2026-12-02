# Search routines

Driver line 15 dispatches to exhaustive or one, and the latter selects match3 or match5. Keeping this dispatch in a single Node.js entry gives all methods the same target fixtures and candidate verifier.

| Function | Calls in the search module |
|---|---|
| setup | 107, 159, 325, 383, 451, 472 |
| makeSide, fillSide, mixedBits | 108 and 159, 165, 166 |
| context | 127, 165, 209, 234, 456 |
| output | 48, 62, 100, 172, 464 |
| outputKernel | 118, 145, 173, 370, 434, 480 |
| fillFast, search, validate, test | 128, 168 and 179, 451, 489 |
| inverseWord | 326, 384, 461 |
| quadratic, packedBlueModel, redMaskTables | 327 and 385, 327 and 385, 328 and 386 |
| advance, subset, grayOrigins | 343 and 403, 345 and 405, 334 and 394 and 452 |
| f3, n6 | Unused legacy helpers retained in the exact source copy |

The ordered-candidate self-test compares lists against direct evaluation. The benchmark asserts use historical hit and verification counts.
