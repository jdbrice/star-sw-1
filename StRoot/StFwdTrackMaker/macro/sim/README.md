# Additional Notes specific for runing the code with simulation

## The geometry footing lives in the FILENAME

A `.fzd` records nothing about the detector GEANT ran on: not the AGML tag, not
whether the survey was applied, not which DB lane the constants came from. Reco
has to be told all three, and telling it by hand went wrong twice in December
2026 -- a cache built an hour after the FST wedge mirror paired with a sample
from before it, and a y2024 geometry reconstructed on the Run-22 *unaligned*
lane. Neither announced itself.

So the footing goes in the name, and reco reads it back:

```
<stem>.run<N>.<geomtag>.<ideal|misalign>.<sdt>.fzd

sim.run20261216.y2022c.ideal.sdt20211112.000004.fzd
pythia.JPsi.vz0.run1.y2022c.ideal.sdt20211112.000004.fzd
jpsi.run12334342.y2022c.misalign.sdt20211112.000004.fzd
fwd_lambda_gun.run20261109.y2022c.ideal.sdt20211112.000004.fzd
```

Written by `gen.C` (`fwdStampGeom`), and by `lambda.C`, `jpsi.C` and
`runPythia.C`, which each build the same shape. Read by `sim.C`
(`fwdParseGeomStamp`), which sets `GeomTag`, `Misalign` and `_sdt` from it, so

```sh
root4star -l -b -q 'sim.C("sim.run20261216.y2022c.misalign.sdt20211112.000004.fzd",10)'
```

reconstructs on exactly the detector that made the hits, with no further
arguments. Rules:

- **The stamp must be LAST.** The parser keys on the token that is exactly
  `ideal` or `misalign`, then joins *everything after it* into the DB lane --
  that is how a dotted lane like `sdt20211112.000004` survives. Anything
  appended after the lane is read as part of the lane. Prefix instead: the
  condor submit files put `job_${JOBID}_` on the front for this reason.
- **An explicit `sim()` argument beats the name**, and says so in a WARNING.
  That is how you deliberately cross them.
- **The name beats the globals**, also with a WARNING. Set `TrustFileName=false`
  if you mean a hand-set global to stand against a stamped name.
- **Unstamped files still run.** Every sample made before 2026-12-16 has no
  stamp; `sim.C` says so and falls back to its arguments and globals, exactly as
  it always did.
- When a prebuilt `fGeom` cache is in use it still decides the geometry, so the
  stamp becomes a *check* on the cache instead: `sim.C` warns if the cache name
  does not carry the sample's tag and misalign state.

Not yet stamped: `StRoot/StFcsFastSimulatorMaker/macro/runSimFlat.C`, which made
the `ele*.fzd` samples. It is in another package, and it has the same two faults
this convention exists to catch -- `y2017` in its bfc string against `dev2022=1`
in its `geometry()` call, and no `sdt` at all.


## *** Setup code (from https://github.com/jdbrice/star-sw-1/blob/fwd-tracking/StRoot/StFwdTrackMaker/macro/README.md)

Perform a sparse checkout and hop onto the `fwd-tracking` branch
```sh
git clone --no-checkout git@github.com:jdbrice/star-sw-1.git
cd star-sw-1
git config core.sparseCheckout true

touch .git/info/sparse-checkout
echo "StDb" >> .git/info/sparse-checkout
echo "StarDb" >> .git/info/sparse-checkout
echo "StRoot/RTS" >> .git/info/sparse-checkout
echo "StRoot/StBFChain" >> .git/info/sparse-checkout
echo "StRoot/StEvent" >> .git/info/sparse-checkout
echo "StRoot/StFst*" >> .git/info/sparse-checkout
echo "StRoot/StFtt*" >> .git/info/sparse-checkout
echo "StRoot/StFwd*" >> .git/info/sparse-checkout
echo "StRoot/StFcs*" >> .git/info/sparse-checkout

git checkout fwd-tracking
```

Setup the environment, build the code, and perform the one-time build of the root geometry
```sh
source StRoot/StFwdTrackMaker/macro/env.sh
cons
./StRoot/StFwdTrackMaker/macro/build_geom.C
```

## *** Running particle gun MC:

```bash
ln -s StRoot/StFwdTrackMaker/macro/sim sim
sim/run_batch_fast 1 3
root -b -q sim/plot.C'(0,3,1)'
sim/run_batch_fast 1 5
root -b -q sim/plot.C'(0,5,1)'
sim/run_batch_fast 1 8
root -b -q sim/plot.C'(0,8,1)'
```

## *** Running PYTHIA

```bash
cp sim/runPythia.C .
cp sim/runSimBfc.C .
roo4star -b -q runPythia.C'(10,1,"JPsi")'
roo4star -b -q runSimBfc.C'(10,1,"JPsi")'
root -b -q sim/plot.C'(1,"JPsi")'
root -b -q sim/plotDilep.C'(1,"JPsi")'
```

## *** Submit PYTHIA jobs

```bash
cp sim/runpythia .
mkdir fcs2022 (or ln -s <your fzd data disk> fcs2022)
mkdir hist    (or ln -s <your hist disk> hist)
(edit sim/submitpythia.pl, esp nogeant=0 for running GEANT, nogeant=1 for just running analysis)
sim/submitpythia  
more condor/submit_pythia.txt
sim/submitpythia submit
sim/merge_pythia.pl or merge_dybg.pl
root -b -q sim/plotDilep.C'(0,"JPsi")'
root -b -q sim/plot.C'(0,"JPsi")'
```

thank you Akio
