# Name: Save Objects
# Version: 1.1
# Date: 2026-12-10
# Author: William Sandor, Evangelos Papadopoulos, Gerasimos Papadopoulos
# Summary: Choose molecular objects and export each to a CA residue CSV file.
# Usage: save_objects [directory] [enabled_only] [object_names]

"""PyMOL plugin for exporting molecular objects as residue CSV files."""

from __future__ import annotations

from pathlib import Path

try:
    from pymol import cmd
except Exception:  # Allow importing and testing outside PyMOL.
    cmd = None

from ..save_selection import export_selections


def _parse_enabled_only(value):
    if value in (False, 0, "0", "false", "False", ""):
        return False
    if value in (True, 1, "1", "true", "True"):
        return True
    raise ValueError("enabled_only must be 0 or 1.")


def _parse_object_names(object_names):
    if not object_names:
        return []
    if isinstance(object_names, str):
        names = object_names.replace(",", " ").split()
    else:
        names = list(object_names)
    return list(dict.fromkeys(name.strip() for name in names if name.strip()))


def _molecular_object_names():
    names = cmd.get_names("objects", enabled_only=0) or []
    return [name for name in names if cmd.get_type(name) == "object:molecule"]


def _select_enabled_objects(list_widget, qtcore):
    enabled_names = set(cmd.get_names("objects", enabled_only=1) or [])
    for index in range(list_widget.count()):
        item = list_widget.item(index)
        state = qtcore.Qt.Checked if item.text() in enabled_names else qtcore.Qt.Unchecked
        item.setCheckState(state)


def _open_object_dialog(object_names, directory=""):
    try:
        from pymol import plugins
        from pymol.Qt import QtCore, QtWidgets
    except Exception as exc:
        raise RuntimeError(f"The object checklist requires PyMOL's Qt interface: {exc}")

    parent = None
    try:
        parent = plugins.get_qtwindow()
    except Exception:
        pass

    dialog = QtWidgets.QDialog(parent)
    dialog.setWindowTitle("Save Selected Objects")
    dialog.setMinimumWidth(420)
    layout = QtWidgets.QVBoxLayout(dialog)
    layout.addWidget(QtWidgets.QLabel("Choose molecular objects to export:", dialog))

    list_widget = QtWidgets.QListWidget(dialog)
    for name in object_names:
        item = QtWidgets.QListWidgetItem(name)
        item.setFlags(item.flags() | QtCore.Qt.ItemIsUserCheckable)
        item.setCheckState(QtCore.Qt.Unchecked)
        list_widget.addItem(item)
    layout.addWidget(list_widget)

    list_buttons = QtWidgets.QHBoxLayout()
    select_all_button = QtWidgets.QPushButton("Select All", dialog)
    select_enabled_button = QtWidgets.QPushButton("Select Enabled", dialog)
    select_none_button = QtWidgets.QPushButton("Select None", dialog)
    list_buttons.addWidget(select_all_button)
    list_buttons.addWidget(select_enabled_button)
    list_buttons.addWidget(select_none_button)
    layout.addLayout(list_buttons)
    select_all_button.clicked.connect(
        lambda: [list_widget.item(i).setCheckState(QtCore.Qt.Checked) for i in range(list_widget.count())]
    )
    select_enabled_button.clicked.connect(
        lambda: _select_enabled_objects(list_widget, QtCore)
    )
    select_none_button.clicked.connect(
        lambda: [list_widget.item(i).setCheckState(QtCore.Qt.Unchecked) for i in range(list_widget.count())]
    )

    folder_row = QtWidgets.QHBoxLayout()
    folder_edit = QtWidgets.QLineEdit(
        str(Path(directory).expanduser() if directory else Path.cwd()), dialog
    )
    browse_button = QtWidgets.QPushButton("Browse...", dialog)
    folder_row.addWidget(folder_edit)
    folder_row.addWidget(browse_button)
    layout.addLayout(folder_row)

    def browse_folder():
        path = QtWidgets.QFileDialog.getExistingDirectory(dialog, "CSV output folder", folder_edit.text())
        if path:
            folder_edit.setText(path)

    browse_button.clicked.connect(browse_folder)

    action_row = QtWidgets.QHBoxLayout()
    save_button = QtWidgets.QPushButton("Save CSVs", dialog)
    cancel_button = QtWidgets.QPushButton("Cancel", dialog)
    action_row.addStretch(1)
    action_row.addWidget(save_button)
    action_row.addWidget(cancel_button)
    layout.addLayout(action_row)
    cancel_button.clicked.connect(dialog.reject)

    def save_checked():
        selected_names = [
            list_widget.item(i).text()
            for i in range(list_widget.count())
            if list_widget.item(i).checkState() == QtCore.Qt.Checked
        ]
        if not selected_names:
            QtWidgets.QMessageBox.warning(dialog, "Save Objects", "Select at least one object.")
            return
        try:
            files = export_selections(selected_names, folder_edit.text())
        except Exception as exc:
            QtWidgets.QMessageBox.critical(dialog, "Save Objects", str(exc))
            return
        QtWidgets.QMessageBox.information(dialog, "Save Objects", f"Saved {len(files)} CSV file(s).")
        dialog.accept()

    save_button.clicked.connect(save_checked)
    execute = getattr(dialog, "exec", None) or dialog.exec_
    execute()


def save_objects(directory="", enabled_only=0, object_names=""):
    """Choose molecular objects in a dialog or export explicit names from the command line.

    Usage: save_objects [directory] [enabled_only] [object_names]

    enabled_only is 0 (all molecular objects) or 1 (enabled objects only).
    object_names is an optional space- or comma-separated list; providing it
    exports those objects directly without opening the checklist.
    """
    if cmd is None:
        raise RuntimeError("save_objects must be run inside PyMOL.")

    enabled_only = _parse_enabled_only(enabled_only)
    all_names = _molecular_object_names()
    requested_names = _parse_object_names(object_names)
    if requested_names:
        unknown_names = [name for name in requested_names if name not in all_names]
        if unknown_names:
            raise ValueError(f"Unknown molecular object(s): {', '.join(unknown_names)}")
        candidate_names = requested_names
    else:
        candidate_names = all_names

    if enabled_only:
        enabled_names = set(cmd.get_names("objects", enabled_only=1) or [])
        candidate_names = [name for name in candidate_names if name in enabled_names]

    if not candidate_names:
        qualifier = "enabled " if enabled_only else ""
        print(f"[save_objects] No {qualifier}molecular objects found.")
        return []

    if requested_names:
        return export_selections(candidate_names, directory)

    _open_object_dialog(candidate_names, directory)
    return []


def _run_default():
    try:
        save_objects()
    except Exception as exc:
        print(f"[save_objects] {exc}")


def _register_commands():
    if cmd is not None:
        cmd.extend("save_objects", save_objects)


def __init_plugin__(app=None):
    _register_commands()
    try:
        from pymol.plugins import addmenuitem

        addmenuitem("Protein Tools|Choose Objects to Save (CSV)...", _run_default)
    except Exception:
        try:
            app.rootmenu.addmenuitem(
                "Plugin",
                "command",
                "Choose Objects to Save (CSV)...",
                label="Choose Objects to Save (CSV)...",
                command=_run_default,
            )
        except Exception:
            pass


_register_commands()
