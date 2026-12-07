"""Compare the rebuilt figure PDFs with their manuscript references at 135 dpi."""

from pathlib import Path
from shutil import which
from subprocess import CalledProcessError, check_output


ROOT = Path(__file__).resolve().parent
OUTPUT_DIRS = {
    # Figures 1–7, in manuscript order
    "fig_schematic.pdf": "figuras",
    "fig_isolated.pdf": "figuras",
    "fig_block.pdf": "figuras",
    "figure3_blocks_heatmap.pdf": "figuras",
    "fig_distance64.pdf": "figuras",
    "figure_heatmap_m64.pdf": "figura_distancia_anat",
    "real_data.pdf": "analisis_ABIDE/figures",
    # Figures S1–S10, in supplement order
    "listing1_critical_edges.pdf": "figuras",
    "combined_test.pdf": "figuras",
    "figure_paper_isolated_n100.pdf": "figura_aisladas",
    "fig_random.pdf": "figuras",
    "figure_montages.pdf": "figura_distancia_anat",
    "fig_distance128.pdf": "figuras",
    "fig_distance32.pdf": "figuras",
    "si_null.pdf": "figuras",
    "si_sweep.pdf": "figuras",
    "fig_small_n.pdf": "figuras",
}


def render(path):
    # Compare page dimensions and RGB samples, independent of PDF creation dates.
    return check_output(["pdftoppm", "-r", "135", str(path)])


def main():
    if which("pdftoppm") is None:
        raise SystemExit("Install Poppler (pdftoppm) to compare page images.")
    reference_dir = ROOT / "figures"
    references = {path.name for path in reference_dir.glob("*.pdf")}
    missing = OUTPUT_DIRS.keys() - references
    unexpected = references - OUTPUT_DIRS.keys()
    if missing or unexpected:
        if missing:
            print("Missing reference PDFs:", ", ".join(sorted(missing)))
        if unexpected:
            print("Unexpected reference PDFs:", ", ".join(sorted(unexpected)))
        return 1

    matches = 0
    for name, folder in OUTPUT_DIRS.items():
        reference = reference_dir / name
        generated = ROOT / "reproducir_paper" / folder / name
        if not generated.is_file():
            status = "MISSING"
        else:
            try:
                identical = render(generated) == render(reference)
            except CalledProcessError:
                status = "RENDER FAILED"
            else:
                status = "MATCH" if identical else "DIFFERENT"
                matches += int(identical)
        print(f"{status:14} {reference.name}")

    print(f"{matches} of {len(references)} figures match at 135 dpi.")
    return int(matches != len(references))


if __name__ == "__main__":
    raise SystemExit(main())
