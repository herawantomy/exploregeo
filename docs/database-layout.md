# Database layouts

Exploregeo reads rock samples from your database with a few SQL queries kept in a small YAML file, the
**layout**. The code stays the same for any database product; only the layout changes. Every query must be a
`SELECT` - the connection is opened read-only.

```yaml
name: My database
grid_to_epsg: {UTM38N: 32638}         # grid name stored with the samples -> EPSG code
exclude_site_types: [STOCKPILE, FLOAT] # site types that are not rock in place
projects_sql: SELECT project, COUNT(*) AS n FROM samples GROUP BY project
rock_sql: >-
  SELECT site_id, x, y, grid, code, description, site_type FROM samples WHERE project = '{project}'
orientation_sql: >-                     # optional: layering readings
  SELECT type, dip, dip_direction, x, y FROM structures WHERE project = '{project}'
```

| Query | Columns | Needed |
|---|---|---|
| `projects_sql` | `project`, `n` | yes |
| `rock_sql` | `site_id, x, y, grid, code, description, site_type` | yes |
| `orientation_sql` | `type, dip, dip_direction, x, y` | no |
| `trench_site_sql`, `trench_survey_sql`, `trench_geology_sql` | trench start, azimuth and logged intervals | no |
| `drill_lith_sql` | `hole, x, y, from_m, to_m, code, texture, comments` (names metamorphic rocks from drill fabric) | no |
| `code_library_sql` | code, description (legend text) | no |

`{project}` is replaced by the project code. A worked example is
[`demo_sqlite.yaml`](../src/exploregeo/data/layouts/demo_sqlite.yaml), used by `exploregeo demo`.
