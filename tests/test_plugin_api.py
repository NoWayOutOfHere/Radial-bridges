"""Loads orca_radial_bridges_any.py the way OrcaSlicer 2.5 does (with an `orca` module present) against a stub of the
API surface the plugin uses, and runs its capabilities. Catches mistakes in the plugin-only code path."""
import importlib.util
import json
import os
import shutil
import sys
import tempfile
import types
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PLUGIN = os.path.join(os.path.dirname(HERE), "orca_radial_bridges_any.py")
SAMPLE = os.path.join(HERE, "gcode", "ringnut_orig.gcode")


def make_orca_stub(storage, process_value=""):
    orca = types.ModuleType("orca")
    registered = []

    class Result:
        def __init__(self, ok, message="", code=None):
            self.ok, self.message, self.code = ok, message, code

    class ExecutionResult:
        @staticmethod
        def success(message="", data=None):
            return Result(True, message)

        @staticmethod
        def failure(code, message=""):
            return Result(False, message, code)

        @staticmethod
        def skipped(message=""):
            return Result(True, message)

    class Base:
        def __init__(self, config=None):
            self._config = config

        def get_config(self):
            return self._config

    class Edit:
        target_name = "0.20mm Standard"
        changes = {}

        def set(self, key, value):
            Edit.changes[key] = value

        def commit(self):
            Edit.committed = True

    class Preset:
        name = "0.20mm Standard"

        def config_value(self, key):
            return process_value if key == "slicing_pipeline_plugin" else None

    class Bundle:
        def current_process_preset(self):
            return Preset()

        def full_config_value(self, key):
            return process_value

    orca.slicing = types.SimpleNamespace(SlicingPipelineCapabilityBase=Base,
                                         Step=types.SimpleNamespace(psGCodePostProcess="pp", posSlice="slice"))
    orca.script = types.SimpleNamespace(ScriptPluginCapabilityBase=Base)
    orca.ExecutionResult = ExecutionResult
    orca.PluginResult = types.SimpleNamespace(RecoverableError="recoverable", FatalError="fatal")
    orca.host = types.SimpleNamespace(
        app_info=lambda: {"language": "de_DE"},
        plugin=types.SimpleNamespace(storage=lambda: storage),
        preset=types.SimpleNamespace(process=types.SimpleNamespace(begin_update=lambda: Edit())),
        preset_bundle=lambda: Bundle())
    orca.base = object
    orca.plugin = lambda cls: cls
    orca.register_capability = registered.append
    orca._registered = registered
    orca._edit = Edit
    return orca


def load_plugin(orca):
    sys.modules["orca"] = orca
    try:
        spec = importlib.util.spec_from_file_location("radial_bridges_plugin", PLUGIN)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    finally:
        del sys.modules["orca"]


class PluginApi(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_header_declares_plugin(self):
        head = open(PLUGIN, encoding="utf-8").read(800)
        self.assertIn("[tool.orcaslicer.plugin]", head)
        self.assertIn('name = "Radial Bridges"', head)
        self.assertIn("shapely", head)

    def test_registers_and_runs_at_post_process(self):
        orca = make_orca_stub(self.tmp)
        mod = load_plugin(orca)
        plugin = mod.RadialBridgesPlugin()
        plugin.register_capabilities()
        names = [cls.__name__ for cls in orca._registered]
        self.assertEqual(names, ["RadialBridges", "AddToProcess"])
        cap = mod.RadialBridges(json.dumps({"max_span_mm": 30}))
        self.assertEqual(cap.get_name(), "Radial Bridges")
        self.assertIn("Radialbrücken aktiv", cap.get_config_ui())
        gcode = os.path.join(self.tmp, "plate_1.gcode")
        shutil.copy(SAMPLE, gcode)
        # other steps are ignored
        self.assertTrue(cap.execute(types.SimpleNamespace(step="slice", gcode_path="")).ok)
        res = cap.execute(types.SimpleNamespace(step="pp", gcode_path=gcode))
        self.assertTrue(res.ok, res.message)
        self.assertIn("1 bridge reworked", res.message)
        self.assertIn("; Radial Bridges v", open(gcode, encoding="latin-1").read())
        self.assertTrue(os.path.exists(os.path.join(self.tmp, "last-report.json")))

    def test_disabled_config_leaves_file(self):
        orca = make_orca_stub(self.tmp)
        mod = load_plugin(orca)
        gcode = os.path.join(self.tmp, "plate_1.gcode")
        shutil.copy(SAMPLE, gcode)
        before = open(gcode, "rb").read()
        res = mod.RadialBridges(json.dumps({"enabled": False})).execute(types.SimpleNamespace(step="pp", gcode_path=gcode))
        self.assertTrue(res.ok)
        self.assertEqual(open(gcode, "rb").read(), before)

    def test_bad_config_is_reported_not_raised(self):
        orca = make_orca_stub(self.tmp)
        mod = load_plugin(orca)
        gcode = os.path.join(self.tmp, "plate_1.gcode")
        shutil.copy(SAMPLE, gcode)
        res = mod.RadialBridges(json.dumps({"max_span_mm": -5})).execute(types.SimpleNamespace(step="pp", gcode_path=gcode))
        self.assertFalse(res.ok)

    def test_add_to_process_keeps_other_plugins(self):
        orca = make_orca_stub(self.tmp, process_value="Other Plugin")
        mod = load_plugin(orca)
        res = mod.AddToProcess().execute()
        self.assertTrue(res.ok, res.message)
        self.assertEqual(orca._edit.changes["slicing_pipeline_plugin"], "Other Plugin;Radial Bridges")

    def test_add_to_process_twice(self):
        orca = make_orca_stub(self.tmp, process_value="Other Plugin;Radial Bridges")
        mod = load_plugin(orca)
        res = mod.AddToProcess().execute()
        self.assertIn("already", res.message)


if __name__ == "__main__":
    unittest.main()
