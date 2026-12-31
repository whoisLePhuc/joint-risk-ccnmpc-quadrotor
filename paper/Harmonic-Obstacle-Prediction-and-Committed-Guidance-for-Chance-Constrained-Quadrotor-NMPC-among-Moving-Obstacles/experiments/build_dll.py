"""Build ccmpc_c/build/ccmpc_controller.dll|.so with gcc/clang, or with `pip install ziglang`."""
import pathlib
import shutil
import subprocess
import sys

C_ROOT = next(p for p in pathlib.Path(__file__).resolve().parents if (p / "ccmpc_c").is_dir()) / "ccmpc_c"
SRC = "quad_dynamics env_corridor voxel_ocbe fov_depth_kf horizon_cov joint_nmpc smc_tracker ccmpc_api".split()

if __name__ == "__main__":
    cc = next(([c] for c in ("gcc", "clang") if shutil.which(c)), None)
    if cc is None:
        cc = [sys.executable, "-m", "ziglang", "cc"] + (["-target", "x86_64-windows-gnu"] if sys.platform == "win32" else [])
    out = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else C_ROOT / "build" / "ccmpc_controller.dll"
    out.parent.mkdir(exist_ok=True)
    cmd = cc + ["-O3", "-std=c99", "-Wall", "-Wextra", "-Iinclude", "-DCCMPC_BUILD_DLL", "-shared", "-o", str(out)]
    cmd += [f"src/{s}.c" for s in SRC] + ([] if sys.platform == "win32" else ["-fPIC", "-lm"])
    print(" ".join(cmd))
    sys.exit(subprocess.call(cmd, cwd=C_ROOT))
