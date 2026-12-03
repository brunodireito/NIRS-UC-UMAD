import os
import platform
import subprocess
from pathlib import Path

RAIZ = Path(os.environ.get("NIRS_RAIZ", r"C:\Users\guilh\Desktop\OneDrive - Universidade de Coimbra\PhD_Project_ARDITI_Guilherme Saldanha\02_Study2_Data Collection Files_PhD_Guilherme Saldanha_UC-UMa-ITI"))
PASTA_DM = RAIZ / "08_Processamento_DM_N51"
PASTA_STROOP = RAIZ / "09_Processamento_Stroop"
CHECKPOINTS_DM = PASTA_DM / "checkpoints"
CHECKPOINTS_STROOP = PASTA_STROOP / "checkpoints"


def carimbo():
    import mne, nilearn, numpy, pandas
    try:
        h = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                    cwd=Path(__file__).parent, text=True).strip()
    except Exception:
        h = "n/d"
    return {"commit": h, "python": platform.python_version(), "mne": mne.__version__,
            "nilearn": nilearn.__version__, "numpy": numpy.__version__,
            "pandas": pandas.__version__}
