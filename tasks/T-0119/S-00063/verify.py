"""Verify the supporting computations and the two predictions on their frozen inputs."""
import json
from pathlib import Path
import coordinate_audit
import public_geometry
import scale_audit
import zeta_audit


def verify():
    root = Path(__file__).resolve().parent
    expected = json.loads((root/"expected.json").read_text(encoding="utf-8"))
    observed = {"coordinate": coordinate_audit.main(), "zeta": zeta_audit.run(),
                "scale": scale_audit.main(), "public_geometry": public_geometry.main()}
    # Field and degree keys in JSON are strings.
    assert json.loads(json.dumps(observed)) == expected, "A computed count or certificate changed"
    scale = observed["scale"]
    return dict(ok=True, small_models=observed["coordinate"]["models"],
                zeta_curves=len(observed["zeta"]["curves"]),
                extension_enumerations=sum(len(c["extensions"]) for c in observed["zeta"]["curves"]),
                pilot_passes=[r["passes"] for r in scale["rows"]],
                joint_prediction_holds=scale["both_pass"], i001_zero_points=observed["public_geometry"]["x_zero_points"])


if __name__ == "__main__":
    print(json.dumps(verify()))
