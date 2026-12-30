# Pythia 8 with Rivet

Event generation with Pythia 8.318 from C++, compared with measurements through Rivet 4.1.5. The results and their discussion are in [`pythia.ipynb`](pythia.ipynb).

| Folder | Content |
|---|---|
| `src/` | `hello.cc` (one event), `ttbar.cc` (first analysis), `run_rivet.cc` (reads command files and passes the events to Rivet in memory) |
| `cards/` | one command file per run, with the settings, the seed, the number of events and the list of analyses |
| `data/` | histograms of each run (`.yoda.gz`) and final statistics of Pythia (`.txt`) |

To compile and to repeat the runs (about 2 hours on one core):

```
make
make runs
```

`pythia8-config`, `rivet-config` and `yoda2yoda` have to be in the path. A single run with other options:

```
bin/run_rivet -c cards/minbias_13.cmnd -o output.yoda.gz -n 20000 -s 7
rivet-mkhtml output.yoda.gz
```

Topics: top pairs, minimum bias at 7 and 13 TeV, hadronic Z decays, jets from photon-photon collisions at LEP 2, models of color reconnection, and the transverse momentum of the Z boson.
The sections of the Pythia worksheet on merging, on Higgs production and on switching off parts of the shower are not included.
