# ONE schema parser guards

The vendored `lib/ONElib.c` in `main` is the upstream Git blob `82cd5f8dcf783cd2b77f63c8b69064f661bc47d2`. Both guards are in commit `fa7ebea`, producing blob `71df518e6f9db883b1995353e214fb03c314cdfe`. Recheck them on the next vendor update. [Upstream source at 178afcbba2f79abc1686e3bd2b8a916969467e83](https://github.com/thegenemyers/FASTGA/blob/178afcbba2f79abc1686e3bd2b8a916969467e83/ONElib.c)

| Site | Original behavior and guard | Valid schema behavior |
|---|---|---|
| `schemaLoadRecord`, O and D | The universal header consists of punctuation and numeric records. The parser creates their type metadata but appends no definition-order entry. Saving a comment at `nDefn-1` wrote before the comment array when `nDefn == 0` (62695845). Save the comment only when a definition was appended. | For each valid user O or D, the type is alphabetic and exactly one entry is appended. The saved index is the old count, equal to the new count minus one. G handling is unchanged. Reading a comment has no side effects. Bootstrap comments have no corresponding definition entry. |
| `schemaAddInfoFromArray` | For a record with zero fields, `infoCreate(0)` leaves the destination pointer null. Skip the zero-byte `memcpy` (62710017). | Zero fields have no bytes to copy. Positive field counts execute the same copy. Registration, list metadata, object flags and binary type codes follow their original paths. |

The upstream behavior at an undefined operation has no portable output guarantee. The invariants above plus differential tests are the basis for preserving intended parsing semantics. A fresh build of upstream ONE and a build with the guarded file both pass the same explicit assertions for header types, primary/secondary names, definition order, user comments, object containment, empty records and typed fields. The guarded test also passes ASan/UBSan. From the repository root:

```sh
gcc -g -O1 -fsanitize=address,undefined -fno-sanitize-recover=all -Ilib \
    scripts/check_onelib_schema.c lib/ONElib.c -lm -lpthread -o /tmp/pga-schema-test
/tmp/pga-schema-test
```

Job 62710156 passed the complete two-rank bounded small6 MPI path with the guards and matched all 24 fixed-reference PAF rows. That comparator has a separately documented historical self-alignment correction. Agreement with it alone cannot certify equality to pristine FastGA.
