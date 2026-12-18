# S4 Class representing a Scoring Batch

S4 Class representing a Scoring Batch

## Slots

- `uuid`:

  character.

- `name`:

  character. User-assigned name.

- `plate_uuids`:

  character. Ordered Plate UUIDs included in this batch.

- `scores`:

  list. Scoring results per strategy/metric.

- `scoring_params`:

  list. Params used in last score_batch().

- `created_at`:

  POSIXct.
