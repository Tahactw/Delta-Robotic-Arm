"""Static parity contract (#1344): scripts/control.py function/method
parameter names vs CONTROL.md parameter anchors.

Pins the exact parameter list of every top-level function and class
method in control.py, and exactly which of those parameter names appear
as whole words in CONTROL.md (the doc-anchored subset) versus which do
not (the pinned divergence).  The anchor check is mechanical
whole-word presence, so a generic English word in the doc counts.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "control.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_PARAMETERS = {'ActuatorModel.__init__': ['self',
                            'tau_s',
                            'rate_limit_rad_s',
                            'deadband_rad',
                            'quantization_rad',
                            'delay_s'],
 'ActuatorModel._validate_q': ['q', 'name'],
 'ActuatorModel.reset': ['self', 'q'],
 'ActuatorModel.step': ['self', 'q_cmd', 'dt'],
 'BacklashCompensator.__init__': ['self', 'deadband'],
 'BacklashCompensator.compensate': ['self', 'target', 'current'],
 'DropPlanner.__init__': ['self',
                          'centre',
                          'interior',
                          'cube_size',
                          'release_z',
                          'margin'],
 'DropPlanner.drop_point': ['self', 'index'],
 'DropPlanner.grid_size': ['self'],
 'PathSegment.__init__': ['self', 'p0', 'p1', 'vmax', 'amax', 'jmax'],
 'PathSegment.at': ['self', 't'],
 'PhaseLogger.record': ['self',
                        'phase',
                        'torque',
                        'closure_error',
                        'tracking_error'],
 'PhaseLogger.summary': ['self'],
 'SCurveProfile.__init__': ['self', 'distance', 'vmax', 'amax', 'jmax'],
 'SCurveProfile._solve': ['self', 'd'],
 'SCurveProfile.sample': ['self', 't'],
 'TorqueController.__init__': ['self', 'kp', 'kd', 'ki', 'cap'],
 'TorqueController.saturation_fraction': ['self'],
 'TorqueController.step': ['self',
                           'error',
                           'error_dot',
                           'feedforward',
                           'dt'],
 '_require_finite': ['name', 'value'],
 'gravity_inertia_feedforward': ['thetas', 'theta_ddots', 'params'],
 'move_duration': ['distance', 'vmax']}

EXPECTED_DOC_ANCHORED = {'ActuatorModel._validate_q': ['q'],
 'ActuatorModel.reset': ['q'],
 'BacklashCompensator.__init__': ['deadband'],
 'BacklashCompensator.compensate': ['current'],
 'DropPlanner.__init__': ['interior'],
 'PathSegment.__init__': ['vmax', 'amax', 'jmax'],
 'PhaseLogger.record': ['phase', 'torque'],
 'SCurveProfile.__init__': ['vmax', 'amax', 'jmax'],
 'TorqueController.__init__': ['kp', 'kd', 'ki', 'cap'],
 'TorqueController.step': ['error', 'feedforward'],
 'move_duration': ['vmax']}

EXPECTED_NOT_DOC_ANCHORED = {'ActuatorModel.__init__': ['self',
                            'tau_s',
                            'rate_limit_rad_s',
                            'deadband_rad',
                            'quantization_rad',
                            'delay_s'],
 'ActuatorModel._validate_q': ['name'],
 'ActuatorModel.reset': ['self'],
 'ActuatorModel.step': ['self', 'q_cmd', 'dt'],
 'BacklashCompensator.__init__': ['self'],
 'BacklashCompensator.compensate': ['self', 'target'],
 'DropPlanner.__init__': ['self',
                          'centre',
                          'cube_size',
                          'release_z',
                          'margin'],
 'DropPlanner.drop_point': ['self', 'index'],
 'DropPlanner.grid_size': ['self'],
 'PathSegment.__init__': ['self', 'p0', 'p1'],
 'PathSegment.at': ['self', 't'],
 'PhaseLogger.record': ['self', 'closure_error', 'tracking_error'],
 'PhaseLogger.summary': ['self'],
 'SCurveProfile.__init__': ['self', 'distance'],
 'SCurveProfile._solve': ['self', 'd'],
 'SCurveProfile.sample': ['self', 't'],
 'TorqueController.__init__': ['self'],
 'TorqueController.saturation_fraction': ['self'],
 'TorqueController.step': ['self', 'error_dot', 'dt'],
 '_require_finite': ['name', 'value'],
 'gravity_inertia_feedforward': ['thetas', 'theta_ddots', 'params'],
 'move_duration': ['distance']}


def _parameter_names(node):
    args = node.args
    names = [arg.arg for arg in args.posonlyargs + args.args]
    if args.vararg is not None:
        names.append("*" + args.vararg.arg)
    names += [arg.arg for arg in args.kwonlyargs]
    if args.kwarg is not None:
        names.append("**" + args.kwarg.arg)
    return names


def script_parameters():
    tree = ast.parse(SCRIPT.read_text())
    found = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            found[node.name] = _parameter_names(node)
        elif isinstance(node, ast.ClassDef):
            for member in node.body:
                if isinstance(
                    member, (ast.FunctionDef, ast.AsyncFunctionDef)
                ):
                    found[f"{node.name}.{member.name}"] = (
                        _parameter_names(member)
                    )
    return found


def doc_anchored(parameters):
    text = DOC.read_text()
    return {
        name: [
            param
            for param in params
            if re.search(
                r"\b" + re.escape(param.lstrip("*")) + r"\b", text
            )
        ]
        for name, params in parameters.items()
    }


def test_control_parameter_names_exact():
    assert script_parameters() == EXPECTED_PARAMETERS


def test_control_parameters_doc_anchored_subset():
    anchored = {
        name: params
        for name, params in doc_anchored(script_parameters()).items()
        if params
    }
    assert anchored == EXPECTED_DOC_ANCHORED


def test_control_parameters_not_doc_anchored_divergence():
    parameters = script_parameters()
    anchored = doc_anchored(parameters)
    missing = {
        name: [p for p in params if p not in anchored[name]]
        for name, params in parameters.items()
    }
    missing = {name: ps for name, ps in missing.items() if ps}
    assert missing == EXPECTED_NOT_DOC_ANCHORED
