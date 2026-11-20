# Fixture observations

This module copies numbers and labels from a toy table into a typed feature product. The input table contains `record`, `measurement` and `label` columns. `record` is a unique identifier in the selected catalog. A record can be omitted. A supplied zero stays zero, and a supplied `NA` stays `NA`.

Freeze this directory with `pipeline.py release --module-dir PATH --output DIRECTORY`. Use the returned release path to initialize a project. Enable the example in the project configuration and provide the table through its `observations` setting. Enable `result_summary` so the generic merge includes the declared product as `fixture_observations.observations.score` and `fixture_observations.observations.note`.
