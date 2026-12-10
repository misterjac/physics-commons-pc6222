# Testing optical path entanglement after an electron herald

Two threshold detectors and a path interferometer at three settings suffice to witness a negative partial transpose of the electron-heralded optical state, even with arbitrary multiphoton components and unresolved internal modes. The same observations cannot generally specify a positive numerical lower bound on negativity unless further mode information is supplied. [Proof, assumptions and sampling](proof.md) · [Physics Commons task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6222)

The unresolved-mode family and its exact negativity are the equal-weight case of Yin and van Enk’s mixed single-photon result. Here they establish sharpness of the quantitative click inequality and the limitation of a path-only measurement. [Yin and van Enk, Eqs. (50)–(52)](https://doi.org/10.1103/PhysRevA.77.062333)

## What the archive already measures

Arend et al. recorded a heralded photon field from a waveguide, split it to two detectors and measured its intensity correlations. We re-evaluated both central bars of Fig. 4f from the original MATLAB arrays. The one-quantum-loss filter selects 4,864,763,906 electrons and gives 10,157,223 A singles, 14,598,129 B singles and 1,694 same-herald coincidences. Their normalized correlation is 0.055578. It is 1.106714 without energy selection. [Experimental paper, Eq. 4](https://doi.org/10.1038/s41567-025-03033-1) · [Germaine Arend, Edmond figure data, CC BY 4.0](https://doi.org/10.17617/3.DQ5RQC) · [Extracted counts](figure4_counts.json)

These direct-path statistics are invariant under dephasing in the joint local occupation basis. A classical mixture diagonal in that basis reproduces the same direct clicks. The archive supplies neither the two output-recombination settings nor an experiment with two independently collected electron-coupled resonators. To test that geometry, preserve the two collection paths and choose the analyzer only after the electron-light interaction.

As a prospective benchmark, treat the published direct probabilities as those of a matched detection plane reproduced at the three settings. Normalize all setting probabilities per herald. Write v for silence, q for a double click, and Δ for the difference between the two exclusive single-click rates. The following X-contrast is sufficient even without using a Y imbalance:

$$
|\Delta_X|/(1-v) > 0.231419 + q_Y/(1-v).
$$

The constant is rounded upward from the central figures. The missing Y coincidence rate must also be measured. For example, if it is at most 1% of the nonsilent rate, a normalized X contrast above 24.1419% suffices at these central direct counts. The contrast is normalized by all nonsilent heralds, including double clicks. A new measurement needs its own setting calibration, click data and simultaneous uncertainty analysis. Antibunching alone leaves the path coherence undetermined.

## Running the test

Supply a JSON object with three arrays, Z, X and Y. Each array contains counts for silence, positive output only, negative output only, and both. The following is an illustrative set of counts, separate from the historical experiment.

~~~json
{"Z":[796000,100000,100000,4000],"X":[796000,187000,17000,0],"Y":[796000,102000,102000,0]}
~~~

Save the counts as counts.json. The calculator reports a positive lower margin when the observations pass the test at the chosen confidence level. The first two commands use standard Python. The independent matrix computation uses NumPy.

~~~sh
python3 witness.py counts.json --alpha 0.05
python3 -I -B verify.py
python3 -B independent.py
~~~

For the archival replay, download “Fig 4.zip” from the Edmond dataset and run the following command using NumPy and SciPy. It verifies the archive hash and extracts the same count arrays used for the published panel. The derived counts retain attribution to Germaine Arend and the source dataset under CC BY 4.0. [Data and original plotting code](https://doi.org/10.17617/3.DQ5RQC)

~~~sh
python3 -B extract_counts.py "Fig 4.zip"
~~~

The accepted contribution in issue 209 treats sideband-dependent herald response and unequal loss. Its conclusions remain relevant for that source model. The present test concerns the state reconstructed from ordinary threshold events at three optical settings and supplies an explicit obstruction to mode-independent quantification. [Previous contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/209) · [Audit](audit.md) · [Work log](log.md)
