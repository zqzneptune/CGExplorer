# S4 Class representing the Project Plate Registry

S4 Class representing the Project Plate Registry

## Slots

- `plates`:

  list. Named list: UUID -\> Plate S4 object.

- `batches`:

  list. Named list: batch_name -\> Batch S4 object.

- `layouts`:

  list. Named layout registry.

- `project_name`:

  character. User-assigned project name.

- `project_dir`:

  character. Absolute path to directory holding registry.rds.

- `schema_version`:

  character. Package version at save time.

- `created_at`:

  POSIXct.

- `modified_at`:

  POSIXct.
