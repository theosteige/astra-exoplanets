# Two-band image constraints for EPIC 211904757

The [summary](summary.csv) pools marginal likelihoods from 20 independent calls to TRICERATOPS with 200,000 draws each, separately for each extraction and contrast assumption. It uses the same companion input files as the [direct estimates](../direct/summary.csv). Each run passes two contrast curves to the unmodified package. The first describes the UKIRT K band. The second represents the CFHT optical limit in the package's Vis filter, weakened by 0.5 mag in the nominal calculation and 1.5 mag in the stress test. These margins test color uncertainty. They do not calibrate every field spectrum. For a magnitude difference beyond the measured sensitivity the search radius expands to 15 arcseconds. The step function uses the next larger measured radius.

Under the nominal curve, FCOR gives FPP 0.50% with a leave-one-seed-out standard error of 0.23 percentage points. The pixel extraction gives 0.71%, SFF 0.91% and PDC 1.59%. The flat-planet-radius test gives 3.53% with FCOR and 5.25% with the pixel extraction. Under the weaker curve SFF, PDC, the increased-noise case and the flat-prior case exceed 1%. NFPP is zero across these calculations. It counts catalog neighbors and cannot be interpreted as excluding a fainter unresolved star.

These calculations **fail the robustness requirement**. Their main sensitivity is the bright eclipsing-binary branch, followed by background blends. They also share the limited bound-companion support of the external-sample interface. See the [event-specific diagnostic](../alternating/README.md) and [population analysis](../INTERPRETATION.md). Reproduce with the validation Python environment after preparing the companion inputs.

```sh
python -B src/epic211_native_cc.py nominal empirical,flat,horne-125,horne-flat,horne,mild,noise,pdc,pos,primary,sap8,sff 20
python -B src/epic211_native_cc.py weak flat,horne,noise,pdc,primary,sff 20
python -B src/epic211_native_cc.py report
```
