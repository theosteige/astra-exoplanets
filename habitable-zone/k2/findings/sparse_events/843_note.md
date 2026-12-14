# EPIC 211950843 and the reported C5 event

This exploratory check uses only the original K2 Campaign 5 FCOR and K2SFF discovery products. The public [Planet Hunters Talk](https://talk.planethunters.org/) discussion DPH0001l84 was flagged in an independent timing audit for a different epoch. The checks use the reported BKJD 2342.52 time as a fixed input and do not require reading any return-visit discussion or data.

The selected event at BKJD 2309.17869 reaches a maximum local signal-to-noise ratio of 6.12 in FCOR and 7.22 in SFF across the evaluated widths. At 2342.52 the FCOR estimates are all nonpositive and SFF reaches only 2.93. A third feature at 2366.85559 appears strongly in FCOR and has the opposite sign in SFF. These are different pipeline views of the same observations, with no evidence for a robust repeating transit between these three times.

Holding the 2309.17869 center out of its own anchored short-period scan, the strongest remaining dip scores are 3.75 and 4.12, below the corresponding 3.97 and 4.89 for brightenings. The first seven integer divisors of the 33.34131 d interval between the selected and reported features give at most 1.22 and 1.80. These trial maxima have no calibrated false-alarm interpretation. The historical description establishes a priority caveat. It does not establish the selected event as a new planetary signal.

Run the script in the K2 directory with the original sparse-event lock.

```
python sparse_843.py ff81c19b99b03f3a06a348a474e82403cffcfaf44da49b6fdcb2c1e5f5a817fc
```
