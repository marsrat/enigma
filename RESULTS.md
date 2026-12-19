# Seven Army messages from 1941

> **Later update (2026-12-18):** A strong **probable key / partial decryption** candidate was subsequently surfaced for **KLJBO** (`03.07.1941`, Nr. 87: `UKW B | I IV II | BZ CH EW GT IY JO LX MQ PU RV`, rings `QVF/YHM` or `PJG/XVN` matching `RGN KUI` exact, or `XGE/FSL` giving `AUI`). The last 3 letters (`47–49`), ring split, and a second `03.07` Enigma copy remain open. See [KLJBO_FINDINGS.txt](KLJBO_FINDINGS.txt) for exact reproduction instructions (keep `-` stepping!), statistics, NARA `T314-1387 p. 391` (`Anlage 23`) context, and July 1941 precedents (`NEWUY`, `SOFGI`, `MVUEH`). The record below is preserved as written at the end of the original 6-hour run.

**No verified decryption so far.** This is a research record. Candidate strings in the logs and arrays include deliberate false-positive controls. None of the settings shown in the examples below is a solution to any of the seven.

## Which records were tested

I used the [dedicated list](https://www.cryptocellar.org/bgac/1941-msg-list-unbroken.html), cross-checked it with the [master inventory](https://www.cryptocellar.org/bgac/1941-msg-list.html), compared the transcripts with the surviving message forms, and checked the [independent compilation](https://satoru.net/crypt/enigma/). The compilation draws on the same archive. It is useful for checking the roster, with limited independence. The underlying forms can establish what was received. They cannot establish whether somebody has privately found a solution.

| Record and original form | Indicator | Body used | Main question |
|---|---|---|---|
| [EHSTQ, 22 June, no. 3](https://www.cryptocellar.org/bgac/spruch/22061941-003-in.pdf) | EFT BEU | 52 | Is the 17:25 overheard message identifiable in the divisional or corps traffic? |
| [RXPSB, 28 June, no. 53](https://www.cryptocellar.org/bgac/spruch/28061941-053-in.pdf) | ZDN QMF | 107 slots, 105 legible | The form says 114 and the unbroken list gives 104. Counting the filled grid yields 112 including the five-letter designator. Slots 18 and 104 of the body are missing. I kept that grid and separately tried two extra gaps. |
| [KLJBO, 3 July, no. 87](https://www.cryptocellar.org/bgac/spruch/03071941-087-in.pdf) | RGN KUI | 50 slots, 46 legible | Was this a request for an overdue report? The four missing positions are 34, 41, 45 and 47. |
| [LXACA, 5 July, no. 100](https://www.cryptocellar.org/bgac/spruch/05071941-100-in.pdf) | OGD PKN | 20 | The form gives 23:40 and 04:45. A [previous-day filing](https://www.cryptocellar.org/bgac/e-keys-july-1941.html) is a hypothesis. |
| [BYQMZ, 30 September, no. 8](https://www.cryptocellar.org/bgac/ultimate-enigma.html) | MGS TPL | 167 slots, 166 legible | Slot 29 missing. The system used by the sender is uncertain. |
| [FKQLZ, 30 September, no. 11](https://www.cryptocellar.org/bgac/ultimate-enigma.html) | RTA SDP | 107 | These last two have unusually even letter counts and neither contains J. |
| [XFEDT, 30 September, no. 12](https://www.cryptocellar.org/bgac/ultimate-enigma.html) | LMO DSV | 97 | See also the [separate statistical analysis](https://satoru.net/crypt/enigma/sep1941/). |

The working ciphertexts are in [messages.json](data/messages.json). A hyphen consumes one press. Original spacing is recorded in the facsimiles. The designated five-letter prefix never enters the rotors in these tests. The [replay script](src/replay.py) compares the full string of letters, verifies the indicator and checks a second implementation. A round trip with the reading produced by an arbitrary key has no independent evidential value. In an incomplete record the missing letters cannot be verified from that copy.

## What the searches establish

The [campaign index](results/INDEX.md) and [research log](LABBOOK.md) give the settings, sources, tests and limitations. Most searches assume a three-wheel Service Enigma, standard entry wheel, I–V without replacement, reflector B and up to ten plug pairs in optimization. The exact completion tests normally require ten. Added restrictions on operator starts, wheel positions and ring letters apply only to the named campaigns.

* **EHSTQ** — e1 and e2 together visited 81,201,120 different effective rotor paths under reflector B. The count comes from 60 orders, 77 distinct ways the wheels can advance relative to the first press, and 17,576 possible starting core offsets. e3 revisited the 26 schedules with no subsequent slow-wheel step, saving every final board that fit the indicator. There were 438,696,960 restarts. The second-stage repair search evaluated 4,048,209,757 board variants including unchanged and duplicate boards. Agreement across up to twelve of sixteen restarts still produced gibberish.
* **KLJBO** — k1 and k2 visited 79,092,000 paths, the corresponding count for 50 positions. k4 separately tested 34,516,800 physical settings, saving all 276,134,400 terminal boards. Its [context check](results/k4/contextual/summary.json) includes scores that omit the proposed phrase. k4p tried another 3,076,866,282 local variations of the shortlisted boards.
* **RXPSB** — r1 used the observed grid and r2 allowed two more erasures, at 27,418,560 paths each without an internal slow-wheel advance. rj1 added exact physical starts and an indicator term on the observed grid. The dynamic alignment searches keep the two original dashes and use independent starting displays for the header and body. They do not supply the two extra letters.
* **LXACA** — a full 20-letter guess can sometimes be rejected exactly. The proposed question `WOBLEIBTTAGESMELDUNG` has no exact solution in the stated model. Allowing four discrepancies yields 994 body fits after deduplication and 435,448 physical configurations. Together they cover every possible second indicator group. There are 37 matches to PKN. See the [full calibration](results/lx10/audit.json).
* **September** — by1, fk1 and xf1 each visited 27,418,560 effective positions on the baseline model. I also tested related indicators, letter balance and repeated text. The statistical anomaly justifies treating the encryption system as an open question. It cannot identify an alternative cipher by itself.

The path counts do not exhaust plugboards. The same machine can appear in several searches. Success rates from controls at a supplied true setting are conditional, and the training data include some of the controls. The counts above cannot be converted into a probability that a message has been eliminated.

## Three leads that do not pass verification

### Was KLJBO chasing a late report?

This is the best **archival lead**. The [corps order, §11](https://catalog.archives.gov/medialz/dc-metro/rg-242/12004195/T314/T314-1389/T314-1389.pdf#page=351) set 21:00 as the deadline for a division's daily supply report. The next page clarifies that receipt counts. [The underlying reporting instructions, pp. 655–656](https://catalog.archives.gov/medialz/dc-metro/rg-242/12004195/T314/T314-1387/T314-1387.pdf#page=655) distinguish it from the numerical report due by 08:00 the following morning. No. 87 was filed at 21:50 on 3 July and received at 22:11. In [a corps report to Panzergruppe 4 at 23:10 that night](https://catalog.archives.gov/medialz/dc-metro/rg-242/12004195/T314/T314-1387/T314-1387.pdf#page=391), the last sentence appears to say that the SS T Division report was missing. The abbreviation is handwritten. Two already solved messages, XIVFG and NZGRZ, ask where a report is. None of these sources supplies the words of no. 87. The order could have changed in the meantime.

I tested questions, demands, supply and route terms, possible signatures and damaged variants. For example, the [question tests](results/k-question/review.txt) expanded 124,378 combinations, 1,514 matching the indicator before deduplication. [Another 2,551 masks](results/k-late/review.txt) gave 304 indicator matches. The remaining text failed to support either family.

In an independent line of work, the fragment `ROLLBAHNDREI` occurred at positions 2–13 of a KLJBO trial. This is the most interesting literal phrase I found there. The [follow-up](results/k-road3/alignment.json) yielded 3,080 paths with plugboards and a matching header, equivalent to 3,139 distinct physical configurations. Only three were in the k4 search grid. Even though the original choice ranked first when ignoring the phrase letters, it had been selected using a language score. Its surrounding letters failed to make sense. I checked 14,060 changes of rotor timing after the fragment, as well as transpositions of letter groups. I found no basis for filling in the four holes or accepting this key. The [whole-archive scan](results/k4/passage/summary.json) also turned up long number strings in unrelated noise.

### Did EHSTQ report the bridge at Ariogala?

There is a very particular coincidence. An [8th Panzer Division message at corps headquarters](https://catalog.archives.gov/medialz/dc-metro/rg-242/12004195/T314/T314-1389/T314-1389.pdf#page=419) and [a divisional copy](https://catalog.archives.gov/medialz/dc-metro/rg-242/12004423/T315/T315-0471/T315-0471.pdf#page=1293) report the capture of the highway bridge near Ariogala. Both appear to show 17:25 on 22 June. The EHSTQ form gives 17:25, overheard at 17:31. But the other time entries on the bridge forms read about 21:25 and 21:30. A four-hour delay or a repeat might explain that. Neither is established. The forms lack the EHSTQ indicator and radio call sign.

I tried plausible German spellings, double location names, unit identifiers and abbreviations. [One test](results/e-br4/plan.json) allowed five errors among the specified letters of `AUTOBAHNBRUECKEBEIA..OG.LA` at the beginning. The 838 masks gave no header-compatible ten-pair completion. A different candidate yielded `AQTXPANFXDIVX`. Correcting it to `AQTXPANZXDIVX` produces X at ciphertext position 8. The recorded letter is R. The [literal result and reset tests](results/discontinuity/case0.json) preserve what happened. No credible second part followed. I rejected the proposed correction.

### Can the short LXACA question be authenticated?

The [two-simulator test](results/replay/failed-guess.json) makes the failure particularly clear. One proposed key matches the indicator. Under it the corrected phrase and its literal output differ in three letters.

| What was tested | Ungrouped letters |
|---|---|
| Body on the form | `ZIXAGNQRKOHBPNKXRLFU` |
| Actual output with that trial key | `WKBLEIBTTALESMEIDUNG` |
| Guessed question | `WOBLEIBTTAGESMELDUNG` |
| Enciphered question | `ZAXAGNQRKOYBPNKARLFU` |

The disagreement is at positions 2, 11 and 16. The odd raw reading is reversible, as expected for a reciprocal machine. With a sufficiently loose guess every possible encrypted indicator can be obtained, as the calibration above shows. This is why I would require outside evidence before crediting any such variant.

## A test of the strongest new vocabulary match

A second EHSTQ search used 64 further message starts and 15,600 ring settings at each of the 60 orders. The [contextual review](results/ej2/contextual/summary.json) records 479,232,000 restarts at 59,904,000 settings. The [full-archive check](results/ej2/passage/summary.json) included all trials, even those outside the shortlist. I then tried 3,723,229,335 local changes on the 8,518,244 shortlisted parents. The saved compact archive and all the shortlisted boards agreed, with 20,640 independent replay samples.

One follow-up trial contained `KOLONNENRAUMX` at 34–46. [An LVI Corps instruction, p. 504](https://catalog.archives.gov/medialz/dc-metro/rg-242/12004195/T314/T314-1386/T314-1386.pdf#page=504) uses this term for transport capacity, specifically room freed up to carry spare parts. The word was already in the dictionary used for scoring. Independent [exact enumeration](results/e-kol/alignment.json) found **3,101** physical configurations with the word and the correct indicator. Even adding the final X left **106**. The trial that led to this check ranks first among those 106 with the fragment hidden, but the surrounding text does not make a readable message. I also tested all 56,816,746 ten-pair boards sharing at least six of its pairs while keeping the same rings, wheels and windows. No defensible extension emerged.

## What I would do next

1. **Find a second record of the 3 July traffic.** Search the LVI A.K. quartermaster outgoing register, the receiving division’s Ib records and any radio logs for 21:50–22:11 on 3 July, call 57q, no. 87, with 55 letters including the identifying group. Look for a repeat or another message with a common day key. The 23:10 report is a reason to prioritize this search. A surviving second copy could also resolve the four missing characters.
2. **Resolve the length discrepancy on RXPSB.** Find a transmitting copy or a repeat of no. 53, 28 June, call 5l8. Keep the 107-slot grid intact as one data set. Only an independent source could pin down the missing positions or support an amended version. A shared day key or an independent plaintext phrase would be much more valuable than another marginal improvement in a language score.
3. **For EHSTQ, identify the radio net.** A contemporary record identifying j3e and a second 22 June intercept from the same net would help decide whether the bridge dispatch is relevant. Verify which time a dispatch book records before treating a time match as evidence. A solved second message with common settings would change the odds substantially.
4. **Before another compute run**, check [saved jobs](results/INDEX.md), [launch arguments](logs/jobs.txt) and the [resume instructions](README.md). Keep genuine untested ranges separate from speculative plans and from searches that already completed. Also calibrate recovery on other short, noisy messages without giving the search their true positions. In particular, the single-control successes do not imply that the same method can reliably recover a 20-letter dispatch.

