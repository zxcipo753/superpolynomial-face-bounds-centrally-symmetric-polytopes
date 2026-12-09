"""Run the four exact finite verifiers and publish their deterministic summary."""

import json
import tempfile
from pathlib import Path

import verify_d6_obstructions
import verify_flag_bounds
import verify_mahler_counterexamples
import verify_polytope_families


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results = {
        "mahler_counterexamples": verify_mahler_counterexamples.verify(),
        "flag_bounds": verify_flag_bounds.verify(),
        "polytope_families": verify_polytope_families.verify(),
        "six_dimensional_obstructions": verify_d6_obstructions.verify(),
    }
    destination = Path(__file__).with_name("verification_summary.json")
    content = json.dumps(results, sort_keys=True, indent=2) + "\n"
    if not destination.exists() or destination.read_text(encoding="utf-8") != content:
        output = tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            newline="\n",
            dir=destination.parent,
            delete=False,
        )
        temporary = Path(output.name)
        try:
            with output:
                output.write(content)
            temporary.chmod(0o644)
            temporary.replace(destination)
        finally:
            temporary.unlink(missing_ok=True)
    print("PASS. All finite verification checks passed.")


if __name__ == "__main__":
    main()
