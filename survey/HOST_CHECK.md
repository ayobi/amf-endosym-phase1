# Host identity check — stage 1a

`scripts/host_check.py` v0.1, the rule of PROTOCOL.md section 5, on 133 runs.

## Verdicts

| Verdict | Runs |
|---|---:|
| pass | 120 |
| fail | 5 |
| unchecked | 8 |

Unchecked is not one thing. A run whose pieces are all under the 60 bp floor cannot be checked at all; one with pieces placed but too few of them has shown too little.

| Why unchecked | Runs |
|---|---:|
| no piece reached 60 bp; the reads are too short to place | 6 |
| only 19 pieces placed, under the 100 a verdict needs | 1 |
| only 14 pieces placed, under the 100 a verdict needs | 1 |

## The AMF names in SILVA

The check rests on these names being in the SILVA file it searches.

| Name | Records |
|---|---:|
| Glomeromycota | 0 |
| Glomeromycotina | 526 |
| Glomeromycetes | 526 |

Genera of Phase 0's AMF hosts, among those records: Gigaspora (15), Rhizophagus (17), Diversispora (11).

## Against what was expected

Stage 1a passes if every expected-pass run passes or is unchecked, and no expected-fail run passes (PROTOCOL.md section 7).

| Run | Expected | Verdict | AMF | Fungal | Placed | OK |
|---|---|---|---:|---:|---:|---|
| SRR36098601 | pass | pass | 196 | 198 | 240 | yes |
| SRR10215375 | pass | pass | 226 | 228 | 306 | yes |
| SRR10215376 | pass | pass | 256 | 261 | 355 | yes |
| SRR10215377 | pass | pass | 321 | 329 | 447 | yes |
| SRR1659836 | pass | pass | 140 | 141 | 199 | yes |
| SRR1659837 | pass | pass | 151 | 154 | 225 | yes |
| SRR1659838 | pass | pass | 116 | 120 | 187 | yes |
| SRR1659839 | pass | pass | 105 | 105 | 157 | yes |
| SRR1659840 | pass | pass | 299 | 299 | 378 | yes |
| SRR1659841 | pass | pass | 269 | 273 | 392 | yes |
| SRR1659842 | pass | pass | 305 | 306 | 448 | yes |
| SRR1659846 | pass | pass | 244 | 245 | 341 | yes |
| SRR1659847 | pass | pass | 229 | 229 | 360 | yes |
| SRR1659850 | pass | pass | 20 | 21 | 276 | yes |
| SRR1659851 | pass | pass | 38 | 39 | 294 | yes |
| SRR15311774 | pass | pass | 40 | 41 | 260 | yes |
| SRR15311775 | pass | pass | 12 | 12 | 248 | yes |
| SRR15311776 | pass | pass | 16 | 16 | 199 | yes |
| SRR36103000 | pass | pass | 196 | 196 | 238 | yes |
| SRR1659843 | pass | pass | 273 | 273 | 395 | yes |
| SRR1659844 | pass | pass | 279 | 284 | 415 | yes |
| SRR1659845 | pass | pass | 264 | 266 | 377 | yes |
| SRR1659848 | pass | pass | 285 | 290 | 403 | yes |
| SRR1659849 | pass | pass | 284 | 286 | 391 | yes |
| SRR1659852 | pass | pass | 33 | 33 | 274 | yes |
| SRR1659853 | pass | pass | 14 | 15 | 264 | yes |
| SRR15311773 | pass | pass | 11 | 12 | 249 | yes |
| SRR15311772 | pass | pass | 10 | 12 | 215 | yes |
| SRR15311771 | pass | pass | 13 | 13 | 231 | yes |
| SRR15311779 | fail | fail | 0 | 0 | 252 | yes |
| SRR15311778 | fail | fail | 2 | 3 | 3,331 | yes |
| SRR15311777 | fail | fail | 0 | 1 | 2,690 | yes |
| SRR36031820 | pass | pass | 166 | 166 | 173 | yes |
| SRR6249698 | pass | pass | 1,090 | 1,099 | 1,269 | yes |
| SRR6249699 | pass | pass | 802 | 819 | 1,118 | yes |
| SRR6249700 | pass | pass | 807 | 822 | 1,149 | yes |
| SRR6249701 | pass | pass | 777 | 800 | 1,164 | yes |
| SRR9002094 | pass | pass | 540 | 608 | 927 | yes |
| SRR9002095 | pass | pass | 645 | 672 | 947 | yes |
| SRR9002098 | pass | pass | 659 | 676 | 974 | yes |
| SRR9002096 | pass | pass | 487 | 516 | 797 | yes |
| SRR9002097 | pass | pass | 594 | 647 | 883 | yes |
| SRR9002099 | pass | pass | 564 | 578 | 804 | yes |
| SRR6039993 | pass | pass | 60 | 61 | 62 | yes |
| SRR6039994 | pass | pass | 302 | 332 | 433 | yes |
| SRR6039995 | pass | pass | 489 | 610 | 1,031 | yes |
| SRR6039996 | pass | pass | 147 | 153 | 209 | yes |
| SRR6039997 | pass | pass | 280 | 318 | 440 | yes |
| SRR6039998 | pass | pass | 267 | 295 | 397 | yes |
| SRR12881900 | pass | pass | 112 | 141 | 210 | yes |
| SRR12881901 | pass | pass | 95 | 134 | 190 | yes |
| SRR12881902 | pass | pass | 95 | 127 | 266 | yes |
| SRR12881903 | pass | pass | 28 | 40 | 229 | yes |
| SRR12881899 | pass | pass | 64 | 95 | 288 | yes |
| SRR12881898 | pass | pass | 88 | 137 | 201 | yes |
| SRR12881897 | pass | pass | 94 | 139 | 199 | yes |
| SRR15461854 | pass | pass | 170 | 316 | 594 | yes |
| SRR15461855 | pass | pass | 368 | 461 | 696 | yes |
| SRR15461856 | pass | pass | 217 | 231 | 337 | yes |
| SRR15461857 | pass | pass | 104 | 114 | 254 | yes |
| SRR15461858 | pass | pass | 284 | 317 | 448 | yes |
| SRR15461859 | pass | pass | 235 | 244 | 448 | yes |
| SRR23080407 | pass | pass | 277 | 314 | 455 | yes |
| SRR23080408 | pass | pass | 274 | 296 | 423 | yes |
| SRR23080409 | pass | pass | 332 | 400 | 578 | yes |
| SRR23080410 | pass | pass | 329 | 372 | 508 | yes |
| SRR23080411 | pass | pass | 250 | 286 | 435 | yes |
| SRR23080414 | pass | pass | 443 | 527 | 742 | yes |
| SRR23080415 | pass | pass | 10 | 10 | 313 | yes |
| SRR23080416 | pass | pass | 9 | 9 | 374 | yes |
| SRR23080417 | pass | pass | 2 | 2 | 312 | yes |
| SRR23080418 | pass | pass | 211 | 236 | 378 | yes |
| SRR23080419 | pass | pass | 215 | 229 | 352 | yes |
| SRR23080420 | pass | pass | 10 | 10 | 381 | yes |
| SRR23080421 | pass | pass | 2 | 2 | 318 | yes |
| SRR23080422 | pass | pass | 268 | 288 | 429 | yes |
| SRR23080423 | pass | pass | 259 | 284 | 440 | yes |
| SRR23080424 | pass | pass | 6 | 8 | 386 | yes |
| SRR23080425 | pass | pass | 1 | 2 | 318 | yes |
| SRR29619574 | pass | pass | 72 | 81 | 247 | yes |
| SRR29619575 | pass | pass | 64 | 75 | 243 | yes |
| SRR29619576 | pass | pass | 29 | 31 | 292 | yes |
| SRR29619577 | pass | pass | 26 | 33 | 264 | yes |
| SRR29619578 | pass | pass | 35 | 38 | 253 | yes |
| SRR29619579 | pass | pass | 28 | 31 | 275 | yes |
| SRR29619580 | pass | pass | 23 | 29 | 250 | yes |
| SRR29619581 | pass | pass | 16 | 18 | 258 | yes |
| SRR29619582 | pass | pass | 55 | 58 | 254 | yes |
| SRR29619583 | pass | pass | 18 | 21 | 247 | yes |
| SRR29619584 | pass | pass | 23 | 29 | 266 | yes |
| SRR29619585 | pass | pass | 46 | 54 | 227 | yes |
| SRR29619586 | pass | pass | 43 | 50 | 218 | yes |
| SRR29619587 | pass | pass | 30 | 37 | 241 | yes |
| SRR29619588 | pass | pass | 44 | 50 | 217 | yes |
| SRR29619589 | pass | pass | 48 | 51 | 279 | yes |
| SRR29619590 | pass | pass | 26 | 31 | 247 | yes |
| SRR29619591 | pass | pass | 22 | 24 | 286 | yes |
| SRR29619592 | pass | pass | 15 | 17 | 222 | yes |
| SRR29619593 | pass | pass | 44 | 52 | 236 | yes |
| SRR29619594 | pass | pass | 54 | 63 | 221 | yes |
| SRR29619595 | pass | pass | 38 | 46 | 227 | yes |
| SRR29619596 | pass | pass | 45 | 52 | 213 | yes |
| SRR29619597 | pass | pass | 43 | 49 | 229 | yes |
| SRR29619598 | pass | pass | 47 | 52 | 292 | yes |
| SRR29619599 | pass | pass | 38 | 49 | 274 | yes |
| SRR29619600 | pass | pass | 24 | 30 | 262 | yes |
| SRR29619601 | pass | pass | 32 | 36 | 273 | yes |
| SRR29619602 | pass | pass | 75 | 88 | 258 | yes |
| SRR29619603 | pass | pass | 57 | 70 | 239 | yes |
| SRR29619604 | pass | pass | 52 | 67 | 258 | yes |
| SRR29619605 | pass | pass | 45 | 56 | 225 | yes |
| SRR2725260 | pass | unchecked | 0 | 0 | 0 | yes |
| SRR2725843 | pass | pass | 83 | 111 | 151 | yes |
| SRR2725844 | pass | pass | 244 | 362 | 500 | yes |
| SRR2725845 | pass | unchecked | 0 | 0 | 0 | yes |
| SRR2726137 | pass | pass | 84 | 106 | 155 | yes |
| SRR2726139 | pass | pass | 212 | 322 | 441 | yes |
| SRR2726140 | pass | pass | 135 | 197 | 253 | yes |
| SRR2726673 | pass | unchecked | 0 | 0 | 0 | yes |
| SRR2726676 | pass | pass | 99 | 127 | 174 | yes |
| SRR2726677 | pass | pass | 280 | 417 | 572 | yes |
| SRR2726679 | pass | unchecked | 0 | 0 | 0 | yes |
| SRR2726836 | pass | pass | 275 | 385 | 554 | yes |
| SRR2726914 | pass | pass | 75 | 96 | 137 | yes |
| SRR2727626 | pass | unchecked | 0 | 0 | 0 | yes |
| SRR2727640 | pass | pass | 221 | 336 | 456 | yes |
| SRR2727641 | pass | pass | 56 | 77 | 120 | yes |
| SRR2727643 | pass | pass | 133 | 216 | 298 | yes |
| SRR5822802 | fail | fail | 0 | 53 | 860 | yes |
| SRR25463646 | fail | unchecked | 0 | 0 | 0 | yes |
| SRR34318875 | fail | fail | 0 | 1 | 459 | yes |
| SRR23819454 | few | unchecked | 0 | 8 | 19 | yes |
| SRR23819564 | few | unchecked | 0 | 0 | 14 | yes |

**Stage 1a passes.**

## Every run

| run | verdict | why | amf | fungal | placed | pieces | short | unplaced | other | amf_genus | amf_genus_pieces | top_genus | top_genus_pieces | sampled | of_pieces |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SRR10215375 | pass |  | 226 | 228 | 306 | 306 | 1,165 | 0 | 78 | Scutellospora | 5 | Scutellospora | 5 | 1,471 | 1,471 |
| SRR10215376 | pass |  | 256 | 261 | 355 | 355 | 1,432 | 0 | 94 | Gigaspora | 12 | Gigaspora | 12 | 1,787 | 1,787 |
| SRR10215377 | pass |  | 321 | 329 | 447 | 447 | 1,071 | 0 | 118 | Gigaspora | 1 | Gigaspora | 1 | 1,518 | 1,518 |
| SRR12881897 | pass |  | 94 | 139 | 199 | 199 | 1,747 | 0 | 60 | Rhizophagus | 8 | Rhizophagus | 8 | 1,946 | 1,946 |
| SRR12881898 | pass |  | 88 | 137 | 201 | 201 | 1,603 | 0 | 64 | Rhizophagus | 13 | Rhizophagus | 13 | 1,804 | 1,804 |
| SRR12881899 | pass |  | 64 | 95 | 288 | 288 | 2,712 | 0 | 193 | Rhizophagus | 4 | Rhizophagus | 4 | 3,000 | 4,109 |
| SRR12881900 | pass |  | 112 | 141 | 210 | 210 | 1,981 | 0 | 69 |  | 0 |  | 0 | 2,191 | 2,191 |
| SRR12881901 | pass |  | 95 | 134 | 190 | 190 | 1,654 | 0 | 56 |  | 0 |  | 0 | 1,844 | 1,844 |
| SRR12881902 | pass |  | 95 | 127 | 266 | 266 | 2,553 | 0 | 139 |  | 0 |  | 0 | 2,819 | 2,819 |
| SRR12881903 | pass |  | 28 | 40 | 229 | 229 | 2,771 | 0 | 189 |  | 0 |  | 0 | 3,000 | 11,077 |
| SRR15311771 | pass |  | 13 | 13 | 231 | 231 | 2,769 | 0 | 218 |  | 0 |  | 0 | 3,000 | 49,020 |
| SRR15311772 | pass |  | 10 | 12 | 215 | 215 | 2,785 | 0 | 203 | Scutellospora | 1 | Scutellospora | 1 | 3,000 | 29,296 |
| SRR15311773 | pass |  | 11 | 12 | 249 | 249 | 2,751 | 0 | 237 |  | 0 |  | 0 | 3,000 | 20,909 |
| SRR15311774 | pass |  | 40 | 41 | 260 | 260 | 2,740 | 0 | 219 | Gigaspora | 1 | Gigaspora | 1 | 3,000 | 91,881 |
| SRR15311775 | pass |  | 12 | 12 | 248 | 248 | 2,752 | 0 | 236 |  | 0 |  | 0 | 3,000 | 48,837 |
| SRR15311776 | pass |  | 16 | 16 | 199 | 199 | 2,801 | 0 | 183 | Scutellospora | 1 | Scutellospora | 1 | 3,000 | 341,715 |
| SRR15311777 | fail |  | 0 | 1 | 2,690 | 2,690 | 28,458 | 0 | 2,689 |  | 0 | Acremonium | 1 |  |  |
| SRR15311778 | fail |  | 2 | 3 | 3,331 | 3,331 | 36,975 | 0 | 3,328 |  | 0 |  | 0 |  |  |
| SRR15311779 | fail |  | 0 | 0 | 252 | 252 | 2,748 | 0 | 252 |  | 0 |  | 0 | 3,000 | 33,691 |
| SRR15461854 | pass |  | 170 | 316 | 594 | 594 | 2,406 | 0 | 278 | Rhizophagus | 10 | Rhizophagus | 10 | 3,000 | 4,851 |
| SRR15461855 | pass |  | 368 | 461 | 696 | 697 | 2,303 | 1 | 235 | Rhizophagus | 24 | Rhizophagus | 24 | 3,000 | 7,371 |
| SRR15461856 | pass |  | 217 | 231 | 337 | 337 | 1,858 | 0 | 106 | Rhizophagus | 24 | Rhizophagus | 24 | 2,195 | 2,195 |
| SRR15461857 | pass |  | 104 | 114 | 254 | 254 | 2,548 | 0 | 140 | Rhizophagus | 9 | Rhizophagus | 9 | 2,802 | 2,802 |
| SRR15461858 | pass |  | 284 | 317 | 448 | 448 | 2,034 | 0 | 131 | Rhizophagus | 12 | Rhizophagus | 12 | 2,482 | 2,482 |
| SRR15461859 | pass |  | 235 | 244 | 448 | 448 | 2,190 | 0 | 204 | Rhizophagus | 37 | Rhizophagus | 37 | 2,638 | 2,638 |
| SRR1659836 | pass |  | 140 | 141 | 199 | 199 | 2,801 | 0 | 58 | Scutellospora | 5 | Scutellospora | 5 | 3,000 | 57,717 |
| SRR1659837 | pass |  | 151 | 154 | 225 | 225 | 2,775 | 0 | 71 | Scutellospora | 4 | Scutellospora | 4 | 3,000 | 9,196 |
| SRR1659838 | pass |  | 116 | 120 | 187 | 187 | 2,813 | 0 | 67 | Scutellospora | 6 | Scutellospora | 6 | 3,000 | 30,553 |
| SRR1659839 | pass |  | 105 | 105 | 157 | 157 | 2,843 | 0 | 52 | Scutellospora | 3 | Scutellospora | 3 | 3,000 | 29,209 |
| SRR1659840 | pass |  | 299 | 299 | 378 | 378 | 2,622 | 0 | 79 | Scutellospora | 5 | Scutellospora | 5 | 3,000 | 17,782 |
| SRR1659841 | pass |  | 269 | 273 | 392 | 392 | 2,608 | 0 | 119 | Scutellospora | 6 | Scutellospora | 6 | 3,000 | 21,266 |
| SRR1659842 | pass |  | 305 | 306 | 448 | 448 | 2,552 | 0 | 142 | Scutellospora | 5 | Scutellospora | 5 | 3,000 | 20,270 |
| SRR1659843 | pass |  | 273 | 273 | 395 | 395 | 2,605 | 0 | 122 | Scutellospora | 6 | Scutellospora | 6 | 3,000 | 24,343 |
| SRR1659844 | pass |  | 279 | 284 | 415 | 415 | 2,585 | 0 | 131 | Scutellospora | 6 | Scutellospora | 6 | 3,000 | 5,217 |
| SRR1659845 | pass |  | 264 | 266 | 377 | 377 | 2,623 | 0 | 111 | Scutellospora | 6 | Scutellospora | 6 | 3,000 | 5,796 |
| SRR1659846 | pass |  | 244 | 245 | 341 | 341 | 2,659 | 0 | 96 | Scutellospora | 5 | Scutellospora | 5 | 3,000 | 41,531 |
| SRR1659847 | pass |  | 229 | 229 | 360 | 360 | 2,640 | 0 | 131 | Scutellospora | 3 | Scutellospora | 3 | 3,000 | 100,263 |
| SRR1659848 | pass |  | 285 | 290 | 403 | 403 | 2,597 | 0 | 113 | Scutellospora | 4 | Scutellospora | 4 | 3,000 | 16,285 |
| SRR1659849 | pass |  | 284 | 286 | 391 | 391 | 2,609 | 0 | 105 | Scutellospora | 4 | Scutellospora | 4 | 3,000 | 13,669 |
| SRR1659850 | pass |  | 20 | 21 | 276 | 276 | 2,724 | 0 | 255 | Scutellospora | 2 | Scutellospora | 2 | 3,000 | 14,450 |
| SRR1659851 | pass |  | 38 | 39 | 294 | 294 | 2,706 | 0 | 255 | Scutellospora | 2 | Scutellospora | 2 | 3,000 | 9,151 |
| SRR1659852 | pass |  | 33 | 33 | 274 | 274 | 2,726 | 0 | 241 | Scutellospora | 1 | Scutellospora | 1 | 3,000 | 14,200 |
| SRR1659853 | pass |  | 14 | 15 | 264 | 264 | 2,736 | 0 | 249 |  | 0 |  | 0 | 3,000 | 10,134 |
| SRR23080407 | pass |  | 277 | 314 | 455 | 455 | 2,545 | 0 | 141 |  | 0 |  | 0 | 3,000 | 140,669 |
| SRR23080408 | pass |  | 274 | 296 | 423 | 423 | 2,577 | 0 | 127 |  | 0 |  | 0 | 3,000 | 110,480 |
| SRR23080409 | pass |  | 332 | 400 | 578 | 578 | 2,226 | 0 | 178 |  | 0 | Fusarium | 4 | 2,804 | 2,804 |
| SRR23080410 | pass |  | 329 | 372 | 508 | 508 | 2,492 | 0 | 136 | Rhizophagus | 29 | Rhizophagus | 29 | 3,000 | 3,955 |
| SRR23080411 | pass |  | 250 | 286 | 435 | 435 | 1,570 | 0 | 149 |  | 0 |  | 0 | 2,005 | 2,005 |
| SRR23080414 | pass |  | 443 | 527 | 742 | 742 | 2,258 | 0 | 215 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 3,137 |
| SRR23080415 | pass |  | 10 | 10 | 313 | 313 | 2,687 | 0 | 303 |  | 0 |  | 0 | 3,000 | 119,578 |
| SRR23080416 | pass |  | 9 | 9 | 374 | 374 | 2,626 | 0 | 365 |  | 0 |  | 0 | 3,000 | 85,094 |
| SRR23080417 | pass |  | 2 | 2 | 312 | 312 | 2,688 | 0 | 310 |  | 0 |  | 0 | 3,000 | 153,756 |
| SRR23080418 | pass |  | 211 | 236 | 378 | 378 | 2,622 | 0 | 142 |  | 0 |  | 0 | 3,000 | 85,971 |
| SRR23080419 | pass |  | 215 | 229 | 352 | 352 | 2,648 | 0 | 123 |  | 0 |  | 0 | 3,000 | 107,630 |
| SRR23080420 | pass |  | 10 | 10 | 381 | 381 | 2,619 | 0 | 371 |  | 0 |  | 0 | 3,000 | 93,533 |
| SRR23080421 | pass |  | 2 | 2 | 318 | 318 | 2,682 | 0 | 316 |  | 0 |  | 0 | 3,000 | 120,102 |
| SRR23080422 | pass |  | 268 | 288 | 429 | 429 | 2,571 | 0 | 141 | Rhizophagus | 3 | Rhizophagus | 3 | 3,000 | 40,624 |
| SRR23080423 | pass |  | 259 | 284 | 440 | 440 | 2,560 | 0 | 156 | Rhizophagus | 6 | Rhizophagus | 6 | 3,000 | 52,369 |
| SRR23080424 | pass |  | 6 | 8 | 386 | 386 | 2,614 | 0 | 378 |  | 0 |  | 0 | 3,000 | 131,949 |
| SRR23080425 | pass |  | 1 | 2 | 318 | 318 | 2,682 | 0 | 316 |  | 0 |  | 0 | 3,000 | 95,875 |
| SRR23819454 | unchecked | only 19 pieces placed, under the 100 a verdict needs | 0 | 8 | 19 | 19 | 148 | 0 | 11 |  | 0 |  | 0 | 167 | 167 |
| SRR23819564 | unchecked | only 14 pieces placed, under the 100 a verdict needs | 0 | 0 | 14 | 14 | 53 | 0 | 14 |  | 0 |  | 0 | 67 | 67 |
| SRR25463646 | unchecked | no piece reached 60 bp; the reads are too short to place | 0 | 0 | 0 | 0 | 34 | 0 | 0 |  | 0 |  | 0 | 34 | 34 |
| SRR2725260 | unchecked | no piece reached 60 bp; the reads are too short to place | 0 | 0 | 0 | 0 | 625 | 0 | 0 |  | 0 |  | 0 | 625 | 625 |
| SRR2725843 | pass |  | 83 | 111 | 151 | 151 | 1,478 | 0 | 40 | Rhizophagus | 6 | Rhizophagus | 6 | 1,629 | 1,629 |
| SRR2725844 | pass |  | 244 | 362 | 500 | 500 | 1,989 | 0 | 138 | Rhizophagus | 22 | Rhizophagus | 22 | 2,489 | 2,489 |
| SRR2725845 | unchecked | no piece reached 60 bp; the reads are too short to place | 0 | 0 | 0 | 0 | 430 | 0 | 0 |  | 0 |  | 0 | 430 | 430 |
| SRR2726137 | pass |  | 84 | 106 | 155 | 155 | 1,263 | 0 | 49 | Glomus | 1 | Glomus | 1 | 1,418 | 1,418 |
| SRR2726139 | pass |  | 212 | 322 | 441 | 441 | 1,795 | 0 | 119 |  | 0 |  | 0 | 2,236 | 2,236 |
| SRR2726140 | pass |  | 135 | 197 | 253 | 253 | 2,747 | 0 | 56 | Glomus | 1 | Glomus | 1 | 3,000 | 4,144 |
| SRR2726673 | unchecked | no piece reached 60 bp; the reads are too short to place | 0 | 0 | 0 | 0 | 570 | 0 | 0 |  | 0 |  | 0 | 570 | 570 |
| SRR2726676 | pass |  | 99 | 127 | 174 | 174 | 1,737 | 0 | 47 | Rhizophagus | 4 | Rhizophagus | 4 | 1,911 | 1,911 |
| SRR2726677 | pass |  | 280 | 417 | 572 | 572 | 2,120 | 0 | 155 | Rhizophagus | 15 | Rhizophagus | 15 | 2,692 | 2,692 |
| SRR2726679 | unchecked | no piece reached 60 bp; the reads are too short to place | 0 | 0 | 0 | 0 | 530 | 0 | 0 |  | 0 |  | 0 | 530 | 530 |
| SRR2726836 | pass |  | 275 | 385 | 554 | 554 | 2,222 | 0 | 169 | Rhizophagus | 18 | Rhizophagus | 18 | 2,776 | 2,776 |
| SRR2726914 | pass |  | 75 | 96 | 137 | 137 | 1,492 | 0 | 41 | Rhizophagus | 6 | Rhizophagus | 6 | 1,629 | 1,629 |
| SRR2727626 | unchecked | no piece reached 60 bp; the reads are too short to place | 0 | 0 | 0 | 0 | 383 | 0 | 0 |  | 0 |  | 0 | 383 | 383 |
| SRR2727640 | pass |  | 221 | 336 | 456 | 456 | 1,952 | 0 | 120 | Rhizophagus | 4 | Rhizophagus | 4 | 2,408 | 2,408 |
| SRR2727641 | pass |  | 56 | 77 | 120 | 120 | 1,118 | 0 | 43 | Acaulospora | 1 | Protoperidinium | 2 | 1,238 | 1,238 |
| SRR2727643 | pass |  | 133 | 216 | 298 | 298 | 2,692 | 0 | 82 | Rhizophagus | 2 | Rhizophagus | 2 | 2,990 | 2,990 |
| SRR29619574 | pass |  | 72 | 81 | 247 | 247 | 2,753 | 0 | 166 |  | 0 |  | 0 | 3,000 | 57,071 |
| SRR29619575 | pass |  | 64 | 75 | 243 | 243 | 2,757 | 0 | 168 |  | 0 |  | 0 | 3,000 | 55,316 |
| SRR29619576 | pass |  | 29 | 31 | 292 | 292 | 2,708 | 0 | 261 |  | 0 |  | 0 | 3,000 | 191,755 |
| SRR29619577 | pass |  | 26 | 33 | 264 | 264 | 2,736 | 0 | 231 |  | 0 |  | 0 | 3,000 | 170,252 |
| SRR29619578 | pass |  | 35 | 38 | 253 | 253 | 2,747 | 0 | 215 |  | 0 |  | 0 | 3,000 | 201,693 |
| SRR29619579 | pass |  | 28 | 31 | 275 | 275 | 2,725 | 0 | 244 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 237,613 |
| SRR29619580 | pass |  | 23 | 29 | 250 | 250 | 2,750 | 0 | 221 |  | 0 |  | 0 | 3,000 | 251,903 |
| SRR29619581 | pass |  | 16 | 18 | 258 | 258 | 2,742 | 0 | 240 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 188,210 |
| SRR29619582 | pass |  | 55 | 58 | 254 | 254 | 2,746 | 0 | 196 |  | 0 |  | 0 | 3,000 | 347,005 |
| SRR29619583 | pass |  | 18 | 21 | 247 | 247 | 2,753 | 0 | 226 |  | 0 |  | 0 | 3,000 | 210,829 |
| SRR29619584 | pass |  | 23 | 29 | 266 | 266 | 2,734 | 0 | 237 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 221,707 |
| SRR29619585 | pass |  | 46 | 54 | 227 | 227 | 2,773 | 0 | 173 |  | 0 |  | 0 | 3,000 | 97,106 |
| SRR29619586 | pass |  | 43 | 50 | 218 | 218 | 2,782 | 0 | 168 |  | 0 |  | 0 | 3,000 | 90,716 |
| SRR29619587 | pass |  | 30 | 37 | 241 | 241 | 2,759 | 0 | 204 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 134,157 |
| SRR29619588 | pass |  | 44 | 50 | 217 | 217 | 2,783 | 0 | 167 |  | 0 | Enterobryus | 1 | 3,000 | 72,089 |
| SRR29619589 | pass |  | 48 | 51 | 279 | 279 | 2,721 | 0 | 228 |  | 0 |  | 0 | 3,000 | 217,175 |
| SRR29619590 | pass |  | 26 | 31 | 247 | 247 | 2,753 | 0 | 216 |  | 0 |  | 0 | 3,000 | 148,008 |
| SRR29619591 | pass |  | 22 | 24 | 286 | 286 | 2,714 | 0 | 262 |  | 0 |  | 0 | 3,000 | 233,923 |
| SRR29619592 | pass |  | 15 | 17 | 222 | 222 | 2,778 | 0 | 205 |  | 0 |  | 0 | 3,000 | 195,106 |
| SRR29619593 | pass |  | 44 | 52 | 236 | 236 | 2,764 | 0 | 184 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 115,776 |
| SRR29619594 | pass |  | 54 | 63 | 221 | 221 | 2,779 | 0 | 158 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 109,055 |
| SRR29619595 | pass |  | 38 | 46 | 227 | 227 | 2,773 | 0 | 181 | Acaulospora | 1 | Acaulospora | 1 | 3,000 | 126,282 |
| SRR29619596 | pass |  | 45 | 52 | 213 | 213 | 2,787 | 0 | 161 |  | 0 |  | 0 | 3,000 | 70,255 |
| SRR29619597 | pass |  | 43 | 49 | 229 | 229 | 2,771 | 0 | 180 | Rhizophagus | 1 | Rhizophagus | 1 | 3,000 | 91,229 |
| SRR29619598 | pass |  | 47 | 52 | 292 | 292 | 2,708 | 0 | 240 |  | 0 |  | 0 | 3,000 | 175,016 |
| SRR29619599 | pass |  | 38 | 49 | 274 | 274 | 2,726 | 0 | 225 | Acaulospora | 1 | Acaulospora | 1 | 3,000 | 152,641 |
| SRR29619600 | pass |  | 24 | 30 | 262 | 262 | 2,738 | 0 | 232 |  | 0 |  | 0 | 3,000 | 274,108 |
| SRR29619601 | pass |  | 32 | 36 | 273 | 273 | 2,727 | 0 | 237 |  | 0 |  | 0 | 3,000 | 150,193 |
| SRR29619602 | pass |  | 75 | 88 | 258 | 258 | 2,742 | 0 | 170 |  | 0 |  | 0 | 3,000 | 75,900 |
| SRR29619603 | pass |  | 57 | 70 | 239 | 239 | 2,761 | 0 | 169 |  | 0 |  | 0 | 3,000 | 58,989 |
| SRR29619604 | pass |  | 52 | 67 | 258 | 258 | 2,742 | 0 | 191 |  | 0 |  | 0 | 3,000 | 50,617 |
| SRR29619605 | pass |  | 45 | 56 | 225 | 225 | 2,775 | 0 | 169 |  | 0 |  | 0 | 3,000 | 67,193 |
| SRR34318875 | fail |  | 0 | 1 | 459 | 459 | 2,541 | 0 | 458 |  | 0 |  | 0 | 3,000 | 20,971 |
| SRR36031820 | pass |  | 166 | 166 | 173 | 173 | 4 | 0 | 7 | Gigaspora | 15 | Gigaspora | 15 | 177 | 177 |
| SRR36098601 | pass |  | 196 | 198 | 240 | 240 | 882 | 0 | 42 | Gigaspora | 2 | Gigaspora | 2 | 1,122 | 1,122 |
| SRR36103000 | pass |  | 196 | 196 | 238 | 238 | 956 | 0 | 42 | Gigaspora | 5 | Gigaspora | 5 | 1,194 | 1,194 |
| SRR5822802 | fail |  | 0 | 53 | 860 | 860 | 2,140 | 0 | 807 |  | 0 |  | 0 | 3,000 | 152,589 |
| SRR6039993 | pass |  | 60 | 61 | 62 | 62 | 2,543 | 0 | 1 | Diversispora | 1 | Diversispora | 1 | 2,605 | 2,605 |
| SRR6039994 | pass |  | 302 | 332 | 433 | 433 | 2,567 | 0 | 101 | Diversispora | 66 | Diversispora | 66 | 3,000 | 5,099 |
| SRR6039995 | pass |  | 489 | 610 | 1,031 | 1,031 | 1,969 | 0 | 421 | Diversispora | 169 | Diversispora | 169 | 3,000 | 9,383 |
| SRR6039996 | pass |  | 147 | 153 | 209 | 209 | 2,791 | 0 | 56 | Diversispora | 15 | Diversispora | 15 | 3,000 | 4,472 |
| SRR6039997 | pass |  | 280 | 318 | 440 | 440 | 2,560 | 0 | 122 | Diversispora | 75 | Diversispora | 75 | 3,000 | 5,368 |
| SRR6039998 | pass |  | 267 | 295 | 397 | 397 | 2,603 | 0 | 102 | Diversispora | 54 | Diversispora | 54 | 3,000 | 5,439 |
| SRR6249698 | pass |  | 1,090 | 1,099 | 1,269 | 1,269 | 1,731 | 0 | 170 | Scutellospora | 18 | Scutellospora | 18 | 3,000 | 13,455,765 |
| SRR6249699 | pass |  | 802 | 819 | 1,118 | 1,118 | 1,882 | 0 | 299 | Scutellospora | 13 | Scutellospora | 13 | 3,000 | 5,164,951 |
| SRR6249700 | pass |  | 807 | 822 | 1,149 | 1,149 | 1,851 | 0 | 327 | Scutellospora | 9 | Scutellospora | 9 | 3,000 | 5,691,321 |
| SRR6249701 | pass |  | 777 | 800 | 1,164 | 1,164 | 1,836 | 0 | 364 | Scutellospora | 12 | Scutellospora | 12 | 3,000 | 5,669,696 |
| SRR9002094 | pass |  | 540 | 608 | 927 | 927 | 2,073 | 0 | 319 | Scutellospora | 15 | Scutellospora | 15 | 3,000 | 132,743 |
| SRR9002095 | pass |  | 645 | 672 | 947 | 947 | 2,053 | 0 | 275 | Scutellospora | 14 | Scutellospora | 14 | 3,000 | 145,723 |
| SRR9002096 | pass |  | 487 | 516 | 797 | 797 | 2,203 | 0 | 281 | Scutellospora | 12 | Scutellospora | 12 | 3,000 | 1,675,387 |
| SRR9002097 | pass |  | 594 | 647 | 883 | 883 | 2,117 | 0 | 236 | Scutellospora | 19 | Scutellospora | 19 | 3,000 | 1,463,803 |
| SRR9002098 | pass |  | 659 | 676 | 974 | 974 | 2,026 | 0 | 298 | Scutellospora | 10 | Scutellospora | 10 | 3,000 | 131,034 |
| SRR9002099 | pass |  | 564 | 578 | 804 | 804 | 2,196 | 0 | 226 | Scutellospora | 14 | Scutellospora | 14 | 3,000 | 766,457 |

## Inputs

- `/home/csb/phase0-data/db/silva/SILVA_144_SSURef_NR99_tax_silva_trunc.fasta`
- `/home/csb/phase0-data/db/silva/taxonomy.tsv`
- `/home/csb/amf-endosym-phase1/survey/expected_hosts.tsv`
