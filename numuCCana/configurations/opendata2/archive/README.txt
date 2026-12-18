Configurations of opendata2 no longer used by the analysis (moved here 2026-12-16): the earlier per-measurement unfolding
configurations (*_unfold), the spacepoint / veto / VtxAct validation configurations, the combined KEmuon_* validations.
The analysis configurations are in ../opendata/ (numucc/studies/make_fakedata_configs.py --sample opendata2).
To use one again: run_validation.py --base opendata2 --configs archive/<name> (it still inherits the opendata2 base files).
