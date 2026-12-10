from pathlib import Path
import sys
import unittest
from unittest.mock import Mock, patch


PACKAGE_ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(PACKAGE_ROOT.parent))
from Protein_Tools import save_objects as plugin


class SaveObjectsTests(unittest.TestCase):
    def setUp(self):
        self.original_cmd = plugin.cmd
        plugin.cmd = Mock()
        self.object_names = ["4TPW", "2XYZ", "group1"]
        self.enabled_names = ["4TPW"]

        def get_names(kind, enabled_only=0):
            return self.enabled_names if enabled_only else self.object_names

        plugin.cmd.get_names.side_effect = get_names
        plugin.cmd.get_type.side_effect = {
            "4TPW": "object:molecule",
            "2XYZ": "object:molecule",
            "group1": "object:group",
        }.__getitem__

    def tearDown(self):
        plugin.cmd = self.original_cmd

    def test_opens_dialog_with_all_molecular_objects(self):
        with patch.object(plugin, "_open_object_dialog") as open_dialog:
            paths = plugin.save_objects("/tmp/output")

        self.assertEqual(paths, [])
        plugin.cmd.get_names.assert_called_once_with("objects", enabled_only=0)
        open_dialog.assert_called_once_with(["4TPW", "2XYZ"], "/tmp/output")

    def test_enabled_only_limits_dialog_to_enabled_molecular_objects(self):
        with patch.object(plugin, "_open_object_dialog") as open_dialog:
            plugin.save_objects("", 1)

        plugin.cmd.get_names.assert_any_call("objects", enabled_only=1)
        open_dialog.assert_called_once_with(["4TPW"], "")

    def test_command_can_export_explicit_object_names(self):
        with patch.object(plugin, "export_selections", return_value=["4TPW_residues.csv"]) as export:
            paths = plugin.save_objects("/tmp/output", 0, "4TPW 2XYZ")

        self.assertEqual(paths, ["4TPW_residues.csv"])
        export.assert_called_once_with(["4TPW", "2XYZ"], "/tmp/output")

    def test_explicit_names_can_be_limited_to_enabled_objects(self):
        with patch.object(plugin, "export_selections", return_value=["4TPW_residues.csv"]) as export:
            paths = plugin.save_objects("/tmp/output", 1, "4TPW,2XYZ")

        self.assertEqual(paths, ["4TPW_residues.csv"])
        export.assert_called_once_with(["4TPW"], "/tmp/output")

    def test_rejects_non_molecular_or_unknown_explicit_names(self):
        with self.assertRaisesRegex(ValueError, "Unknown molecular object"):
            plugin.save_objects("", 0, "group1")

    def test_no_molecular_objects_does_not_open_dialog(self):
        self.object_names = ["group1"]

        with patch.object(plugin, "export_selections") as export:
            with patch.object(plugin, "_open_object_dialog") as open_dialog:
                self.assertEqual(plugin.save_objects(), [])

        export.assert_not_called()
        open_dialog.assert_not_called()

    def test_invalid_enabled_only_value_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "enabled_only must be 0 or 1"):
            plugin.save_objects("", "maybe")

    def test_select_enabled_checks_only_enabled_objects(self):
        class Item:
            def __init__(self, name):
                self.name = name
                self.check_state = None

            def text(self):
                return self.name

            def setCheckState(self, state):
                self.check_state = state

        class ListWidget:
            def __init__(self, names):
                self.items = [Item(name) for name in names]

            def count(self):
                return len(self.items)

            def item(self, index):
                return self.items[index]

        class Qt:
            Checked = 2
            Unchecked = 0

        class QtCore:
            pass

        QtCore.Qt = Qt
        list_widget = ListWidget(["4TPW", "2XYZ"])

        plugin._select_enabled_objects(list_widget, QtCore)

        self.assertEqual(
            [item.check_state for item in list_widget.items],
            [Qt.Checked, Qt.Unchecked],
        )


if __name__ == "__main__":
    unittest.main()