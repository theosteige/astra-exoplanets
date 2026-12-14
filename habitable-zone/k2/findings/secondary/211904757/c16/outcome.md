# EPIC 211904757 recovered in Campaign 16

The search team verified remote commit `faf779952247505e4d360f00043edd3e6d494014` at 2026-12-14 00:12:21 UTC. The first target-specific C16 product in the test was retrieved at 00:12:45.889 UTC. The discovery and test used the [registered rule](protocol.md) with the private timestamp preceding retrieval. The first run produced [result.json](result.json) with SHA-256 `66b1fcb535ca49f0496c6d8a85b33df37e753ea2301bddd98c08cbb3b03148da`. A staged copy containing only the 89 registration files, the result, and the shared local archive reproduced the discovery fit, controls, injections and verdict.

|Reduction|Calibrated score|Phase rank|Estimated depth in ppm|Three event scores|Score without strongest event|
|:--|--:|--:|--:|:--|--:|
|EVEREST FCOR|7.183|1/6453|943 ± 129|4.01, 3.27, 5.61|5.15|
|K2SFF|7.189|1/6453|1097 ± 151|3.43, 3.29, 6.77|4.75|
|PDCSAP|1.669|234/6453|985 ± 576|1.35, 0.49, 2.93|1.37|

All three events had usable coverage in all reductions. EVEREST met every primary condition. K2SFF met the corroboration threshold. PDCSAP met the sign condition only, with a pronounced scale inflation of 3.14 in translated phases. The exposure times and posterior templates were fixed before retrieval. The independent evidence comes from the campaign. The three reductions of that campaign share images, and the phase translations are correlated. A rank here estimates neither a global false-alarm probability nor an astrophysical false-positive probability. The result supports a recurring dimming. Location, binary scenarios, stellar properties and prior reports require separate assessment.

From the K2 package root, with the registered products cached or accessible online, run

```sh
python verify_211904757.py fb5204924d62f12499d58f4634986683e71d96c9afb20b1c154f6d23b0842b49 --refit --retrieve
```
