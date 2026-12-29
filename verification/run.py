"""Run finite checks and compare their output with the archived transcript."""
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
commands = ["verify_adams.py --extended", "verify_hecke.py", "verify_lin_zheng.py"]
log = []
for command in commands:
    print(command, flush=True)
    output = subprocess.check_output(
        [sys.executable, "-E", "-s", "-X", "utf8", "-B",
         *command.split()], cwd=root, text=True, encoding="utf-8")
    print(output, end="")
    log.append("$ python " + command + "\n" + output)
transcript = "\n".join(log)
record = root / "expected.txt"
if sys.argv[1:] == ["--record"]:
    record.write_text(transcript, encoding="utf-8", newline="\n")
elif transcript != record.read_text(encoding="utf-8"):
    raise SystemExit("Output differs from expected.txt. Review the differences.")
else:
    print("All checks passed and matched expected.txt.")
