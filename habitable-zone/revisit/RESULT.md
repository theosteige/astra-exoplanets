# A second epoch for nearby TESS stars

**None of 26 dimming forecasts passed the independent sector test.** No paired brightening passed. We used previously inspected two-minute observations from 2,457 stars to search in both directions. The [allocation](PLAN.md) separates 11,246 discovery visits through Sector 109 from 8,389 potential full-frame visits, including the available part of Sector 111. The [audit](receipt_audit.json) confirms zero common star–sector pairs between the two lists. A sector labelled for testing was never eligible for discovery, even via a different product.

The tests used 95 visits outside the discovery sets and 16 visits to known hosts. For each test the archive includes its forecast, digest, acquisition ledger, extracted flux arrays and individual scores. The [pixel protocol](PIXELS.md) specifies the phase controls and both aperture checks.

* [Known hosts](release/known/score.csv) recovered six of seven planets. The exception, TIC 198485881, had one covered transit and expected significance 2.38. All seven inverted predictions failed. These are previously examined control data.
* [First group](release/trial1/score.csv) contains 17 stars and 51 visits. The maximum calibrated dimming score was 1.08. One brightening forecast lacked coverage. See [selection decisions](trial1_decisions.md).
* [Second group](release/trial2/score.csv) contains nine stars and 44 visits. TIC 311129426 reached 2.67 on a single event with −0.46 in the second aperture and a corrected empirical tail probability of 0.044. TIC 201795995 brightened in the predicted window. Its shorter modulation and the original catalogue precautions are recorded in [the second group decision](trial2_decisions.md). Neither star advances.

Discovery sensitivity was limited. On paired injections from 70 backgrounds the search recovered 4 of 70 signals at one Earth radius, 21 at 1.6 Earth radii and 50 at 2.4 Earth radii under the injection criterion. See [the trial-level measurements](paired_injections.csv). This is a search performance diagnostic and cannot be used as a population occurrence estimate.

## Verification

Run the following from the parent project directory in the search environment. The first command needs no network and also checks the Kepler survey. Subsequent commands score the saved light curves and enforce exact output comparisons. The two early-cycle groups differ in response handling, with the special early-sector response confined to trial2. Raw pixel reconstruction uses the optional restore step, requiring archive access if files are absent.

```sh
set -e
python -B src/visit_audit.py
for name in known trial1 trial2
do
  digest=$(cut -d' ' -f1 "revisit/release/$name/plan.sha256")
  if [ "$name" = trial2 ]
  then
    python -B src/revisit_early.py score "$name" "$digest"
  else
    python -B src/revisit_score.py "$name" "$digest" 2
  fi
done
```

The original run also re-extracted all three groups from the archived pixel stamps. The optional restore command for trial2 is `python -B src/revisit_early.py restore trial2 "$digest"`. For the other groups use `src/revisit_pixels.py` with the appropriate group and digest. The script checks physical sample hashes because cutout services may regenerate transport headers. The repository stores the extracted arrays and retrieval receipts. The full stamp cache stays outside the repository.

