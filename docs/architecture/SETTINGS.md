# Settings files

Default values are data. They live in `resources/settings/*.json` beside the programs and are read when a program starts, so changing one needs no rebuild.

| File | What it sets |
|---|---|
| `systems/<system>.json` | a system's default parameters and its presets |
| `bubble-media.json` | the media of the bubble systems |
| `sweeps.json` | when two orbits are repetitions; which known attractors a refinement starts on |
| `torus-sections.json` | the torus and Poincare panes, their movie and their lines |
| `job-defaults.json` | the numbers a job, query or analysis uses for the entries its request leaves out, by the source file that reads them |
| `views.json` | the views a system's trajectory opens on, and its camera |
| `job-templates.json` | the job that a new solve, post-processing or estimation starts from |
| `control-search.json` | what the form of the K-ROM control search starts with |
| `estimator.json` | what the estimator form starts with |
| `attractor-graph.json` | the components of a bifurcation diagram and their selection |

To change a value for yourself, put a file of the same name, with only the entries that differ, in `%LOCALAPPDATA%\DynSysLab\settings` (`systems\` below it for a system). It is laid over the installed file and survives an update.

Code reads a value by file and dotted path: `core::settings::number("sweeps", "repeats.distance")` (`core/Settings.hpp`). A missing entry is an error, not a silent second default in the code.

In a workflow source file, `request.at("levels").number(jobDefault("flip-cascade.levels"))` reads the request's entry, else the default
(`JobDefaults.hpp`). `py -3.12 tools/build/settings-check.py` finds names that the code and the file do not share. A bare 0, 1 or -1 in such
a place stays in the code: it means "none", "unscaled" or "not given" and is no choice.
