"""Compare the rebuilt figure PDFs with their manuscript references at 135 dpi."""

from pathlib import Path
from shutil import which
from subprocess import CalledProcessError, check_output


ROOT = Path(__file__).resolve().parent
OUTPUT_DIRS = {
    "figure_heatmap_m64.pdf": "figura_distancia_anat",
    "figure_montages.pdf": "figura_distancia_anat",
    "figure_paper_isolated_n100.pdf": "figura_aisladas",
    "real_data.pdf": "analisis_ABIDE/figures",
}


def render(path):
    # Compare page dimensions and RGB samples, independent of PDF creation dates.
    return check_output(["pdftoppm", "-r", "135", str(path)])


def main():
    if which("pdftoppm") is None:
        raise SystemExit("Install Poppler (pdftoppm) to compare page images.")
    references = sorted((ROOT / "figures").glob("*.pdf"))
    if len(references) != 19:
        raise SystemExit(f"Expected 19 reference PDFs in figures/, found {len(references)}.")

    matches = 0
    for reference in references:
        folder = OUTPUT_DIRS.get(reference.name, "figuras")
        generated = ROOT / "reproducir_paper" / folder / reference.name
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
