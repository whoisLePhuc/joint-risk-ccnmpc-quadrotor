@echo off
setlocal EnableExtensions
cd /d "%~dp0"

if not exist "build" mkdir build
if not exist "build\obj" mkdir build\obj
if not exist "build\obj_dll" mkdir build\obj_dll
if not exist "outputs" mkdir outputs
if exist "build\ccmpc_sim_ira.exe" del /Q "build\ccmpc_sim_ira.exe"
if exist "build\obj\main_ira.obj" del /Q "build\obj\main_ira.obj"

set "CORE_SRCS=src\quad_dynamics.c src\env_corridor.c src\voxel_ocbe.c src\fov_depth_kf.c src\horizon_cov.c src\joint_nmpc.c src\smc_tracker.c src\ccmpc_api.c"

where gcc >nul 2>nul
if not errorlevel 1 goto USE_GCC

where clang >nul 2>nul
if not errorlevel 1 goto USE_CLANG

where cl >nul 2>nul
if not errorlevel 1 goto USE_MSVC

set "LCC_ROOT="
if not "%MATLAB_ROOT%"=="" if exist "%MATLAB_ROOT%\sys\lcc64\lcc64\bin\lcc64.exe" set "LCC_ROOT=%MATLAB_ROOT%\sys\lcc64\lcc64"
if "%LCC_ROOT%"=="" (
    for /f "delims=" %%M in ('where matlab 2^>nul') do (
        if exist "%%~dpM..\sys\lcc64\lcc64\bin\lcc64.exe" set "LCC_ROOT=%%~dpM..\sys\lcc64\lcc64"
    )
)
if "%LCC_ROOT%"=="" if exist "C:\Program Files\MATLAB\R2025a\sys\lcc64\lcc64\bin\lcc64.exe" set "LCC_ROOT=C:\Program Files\MATLAB\R2025a\sys\lcc64\lcc64"
if "%LCC_ROOT%"=="" if exist "C:\Program Files\MATLAB\R2024b\sys\lcc64\lcc64\bin\lcc64.exe" set "LCC_ROOT=C:\Program Files\MATLAB\R2024b\sys\lcc64\lcc64"
if "%LCC_ROOT%"=="" if exist "C:\Program Files\MATLAB\R2024a\sys\lcc64\lcc64\bin\lcc64.exe" set "LCC_ROOT=C:\Program Files\MATLAB\R2024a\sys\lcc64\lcc64"
if not "%LCC_ROOT%"=="" goto USE_LCC64

echo [LOI] Khong tim thay trinh bien dich C (gcc/clang/cl/lcc64).
exit /b 1

:USE_GCC
echo [BUILD] Dung GCC (-O3)...
gcc -O3 -Wall -Wextra -std=c99 -Iinclude -DCCMPC_DEFAULT_RISK_MODE=0 -o build\ccmpc_sim_optimized.exe src\main.c %CORE_SRCS% -lm
if errorlevel 1 exit /b 1
gcc -O3 -Wall -Wextra -std=c99 -Iinclude -DCCMPC_DEFAULT_RISK_MODE=1 -o build\ccmpc_sim_uniform.exe src\main.c %CORE_SRCS% -lm
if errorlevel 1 exit /b 1
copy /Y build\ccmpc_sim_optimized.exe build\ccmpc_sim.exe >nul
if errorlevel 1 exit /b 1
gcc -O3 -Wall -Wextra -std=c99 -Iinclude -DCCMPC_BUILD_DLL -shared -o build\ccmpc_controller.dll %CORE_SRCS% -lm
if errorlevel 1 exit /b 1
goto BUILD_OK

:USE_CLANG
echo [BUILD] Dung Clang (-O3)...
clang -O3 -Wall -Wextra -std=c99 -Iinclude -DCCMPC_DEFAULT_RISK_MODE=0 -o build\ccmpc_sim_optimized.exe src\main.c %CORE_SRCS%
if errorlevel 1 exit /b 1
clang -O3 -Wall -Wextra -std=c99 -Iinclude -DCCMPC_DEFAULT_RISK_MODE=1 -o build\ccmpc_sim_uniform.exe src\main.c %CORE_SRCS%
if errorlevel 1 exit /b 1
copy /Y build\ccmpc_sim_optimized.exe build\ccmpc_sim.exe >nul
if errorlevel 1 exit /b 1
clang -O3 -Wall -Wextra -std=c99 -Iinclude -DCCMPC_BUILD_DLL -shared -o build\ccmpc_controller.dll %CORE_SRCS%
if errorlevel 1 exit /b 1
goto BUILD_OK

:USE_MSVC
echo [BUILD] Dung MSVC cl.exe (/O2)...
cl /nologo /O2 /W3 /Iinclude /DCCMPC_DEFAULT_RISK_MODE=0 /Febuild\ccmpc_sim_optimized.exe /Fobuild\obj\ src\main.c %CORE_SRCS%
if errorlevel 1 exit /b 1
cl /nologo /O2 /W3 /Iinclude /DCCMPC_DEFAULT_RISK_MODE=1 /Febuild\ccmpc_sim_uniform.exe /Fobuild\obj\ src\main.c %CORE_SRCS%
if errorlevel 1 exit /b 1
copy /Y build\ccmpc_sim_optimized.exe build\ccmpc_sim.exe >nul
if errorlevel 1 exit /b 1
cl /nologo /O2 /W3 /Iinclude /DCCMPC_BUILD_DLL /LD /Febuild\ccmpc_controller.dll /Fobuild\obj_dll\ %CORE_SRCS%
if errorlevel 1 exit /b 1
goto BUILD_OK

:USE_LCC64
echo [BUILD] Dung MATLAB lcc64 tai "%LCC_ROOT%"...
set "PATH=%LCC_ROOT%\bin;%PATH%"
set "LCC_INC=%LCC_ROOT%\include64"
set "LCC_LIB=%LCC_ROOT%\lib64"

echo   1/3 Bien dich build\ccmpc_sim_optimized.exe ^& ccmpc_sim.exe...
for %%F in (quad_dynamics env_corridor voxel_ocbe fov_depth_kf horizon_cov joint_nmpc smc_tracker ccmpc_api) do (
    lcc64 -c -Zp8 -DNDEBUG -noregistrylookup -Iinclude -I"%LCC_INC%" src\%%F.c -Fobuild\obj\%%F.obj
    if errorlevel 1 exit /b 1
)
lcc64 -c -Zp8 -DNDEBUG -noregistrylookup -DCCMPC_DEFAULT_RISK_MODE=0 -Iinclude -I"%LCC_INC%" src\main.c -Fobuild\obj\main_optimized.obj
if errorlevel 1 exit /b 1
lcclnk64 -s -L"%LCC_LIB%" ^
    build\obj\main_optimized.obj ^
    build\obj\quad_dynamics.obj ^
    build\obj\env_corridor.obj ^
    build\obj\voxel_ocbe.obj ^
    build\obj\fov_depth_kf.obj ^
    build\obj\horizon_cov.obj ^
    build\obj\joint_nmpc.obj ^
    build\obj\smc_tracker.obj ^
    build\obj\ccmpc_api.obj ^
    -o build\ccmpc_sim_optimized.exe
if errorlevel 1 exit /b 1
copy /Y build\ccmpc_sim_optimized.exe build\ccmpc_sim.exe >nul
if errorlevel 1 exit /b 1

echo   2/3 Bien dich build\ccmpc_sim_uniform.exe...
lcc64 -c -Zp8 -DNDEBUG -noregistrylookup -DCCMPC_DEFAULT_RISK_MODE=1 -Iinclude -I"%LCC_INC%" src\main.c -Fobuild\obj\main_uniform.obj
if errorlevel 1 exit /b 1
lcclnk64 -s -L"%LCC_LIB%" ^
    build\obj\main_uniform.obj ^
    build\obj\quad_dynamics.obj ^
    build\obj\env_corridor.obj ^
    build\obj\voxel_ocbe.obj ^
    build\obj\fov_depth_kf.obj ^
    build\obj\horizon_cov.obj ^
    build\obj\joint_nmpc.obj ^
    build\obj\smc_tracker.obj ^
    build\obj\ccmpc_api.obj ^
    -o build\ccmpc_sim_uniform.exe
if errorlevel 1 exit /b 1

echo   3/3 Bien dich build\ccmpc_controller.dll...
for %%F in (quad_dynamics env_corridor voxel_ocbe fov_depth_kf horizon_cov joint_nmpc smc_tracker ccmpc_api) do (
    lcc64 -c -nodeclspec -Zp8 -dll -DNDEBUG -noregistrylookup -Iinclude -I"%LCC_INC%" src\%%F.c -Fobuild\obj_dll\%%F.obj
    if errorlevel 1 exit /b 1
)
lcc64 -c -nodeclspec -Zp8 -dll -DNDEBUG -noregistrylookup -I"%LCC_INC%" "%LCC_ROOT%\mex\lccstub.c" -Fobuild\obj_dll\lccstub.obj
if errorlevel 1 exit /b 1

(
    echo LIBRARY ccmpc_controller.dll
    echo EXPORTS
    echo ccmpc_now_ms
    echo ccmpc_create
    echo ccmpc_destroy
    echo ccmpc_set_risk_mode
    echo ccmpc_get_risk_mode
    echo ccmpc_set_smc_enabled
    echo ccmpc_get_smc_enabled
    echo ccmpc_reset
    echo ccmpc_step
    echo ccmpc_get_obs_pos
    echo ccmpc_get_obs_specs
    echo ccmpc_get_clearance
    echo ccmpc_get_goal
    echo ccmpc_set_scenario
    echo ccmpc_get_scenario
    echo ccmpc_set_obs_motion_profile
    echo ccmpc_set_option
    echo ccmpc_get_option
    echo ccmpc_set_custom_map
    echo ccmpc_get_obs_present
    echo ccmpc_get_corridor
    echo ccmpc_set_delta_max
    echo ccmpc_get_delta_max
    echo ccmpc_get_kkt_residual
    echo ccmpc_set_ablation
    echo ccmpc_set_al_feas
    echo ccmpc_set_psf_horizon
    echo ccmpc_get_feas_diag
    echo ccmpc_set_oracle_pred
    echo ccmpc_set_pred_model
    echo ccmpc_get_gate_diag
    echo ccmpc_get_phase1_diag
    echo ccmpc_diagnose_last_state
    echo ccmpc_compare_opt_vs_uni_frozen
    echo ccmpc_test_kkt_compare
    echo ccmpc_test_narrow_gate
) > build\ccmpc_controller.def

lcclnk64 -s -dll -L"%LCC_LIB%" -entry LibMain ^
    build\obj_dll\lccstub.obj ^
    build\obj_dll\quad_dynamics.obj ^
    build\obj_dll\env_corridor.obj ^
    build\obj_dll\voxel_ocbe.obj ^
    build\obj_dll\fov_depth_kf.obj ^
    build\obj_dll\horizon_cov.obj ^
    build\obj_dll\joint_nmpc.obj ^
    build\obj_dll\smc_tracker.obj ^
    build\obj_dll\ccmpc_api.obj ^
    build\ccmpc_controller.def ^
    -o build\ccmpc_controller.dll
if errorlevel 1 exit /b 1

:BUILD_OK
echo [DONE] Da build xong:
dir /b build\ccmpc_sim_optimized.exe build\ccmpc_sim_uniform.exe build\ccmpc_sim.exe build\ccmpc_controller.dll
exit /b 0
