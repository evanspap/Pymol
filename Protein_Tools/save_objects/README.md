# Save Enabled Objects PyMOL Plugin

Part of the `Protein_Tools` package. Install the parent folder once through
PyMOL's Plugin Manager; do not install this subfolder separately.

Run `save_objects` to open a checklist of all molecular objects. Choose one or
more objects, optionally use **Select All**, **Select Enabled**, or **Select
None**, choose an output folder, and click **Save CSVs**. Non-molecular groups
are excluded. To choose another default folder, run:

```pymol
save_objects /path/to/output
```

Omit the directory to use PyMOL's current working directory. To show only
enabled objects in the checklist, use:

```pymol
save_objects /path/to/output 1
```

To save explicitly named objects directly from the command line, pass a
list as the `object_names` argument:

```pymol
save_objects directory=/path/to/output enabled_only=0 object_names="4TPW 2XYZ"
```

Each `<object>_residues.csv` contains `Chain,Res_Num,Res_Name` columns and one
row per CA atom. Objects without CA atoms produce a header-only CSV. The dialog
is also available under **Plugin > Protein Tools > Choose Objects to Save (CSV)...**.

Run `python3 -m unittest discover -s Protein_Tools/save_objects -p
'test_plugin.py'` from the repository root to execute the mocked tests.
