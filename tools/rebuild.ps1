# Regenerate simulation-data.js from the LS-DYNA and Fluent results. Edit the paths when newer runs finish.
$py   = "C:\Users\Boxuan\Documents\ChatGPT\Additive Sim\.venv-lsdyna\Scripts\python.exe"
$here = $PSScriptRoot
$fea  = "G:\Additive_20261206\Coursework\03_FEA"
$stl  = "G:\Additive_20261206\Coursework\01_CAD\r30_compact_three_exhaust\continuous_centre_gyroid\Fusion\R30ExportSTL\exports"
$cfd  = "G:\Additive_20261206\Coursework\02_CFD\r30_symmetric_final\symmetric_gyroid_sealed_0.9mm_seat0_35Pa_laminar"
$tmp  = Join-Path $env:TEMP "gyroid_page_build"; New-Item -ItemType Directory -Force $tmp | Out-Null

# left window = control, right window = final design
& $py -I "$here\build_impact.py" "$tmp\impact.json" `
    "$fea\r30_coursework_rollbar_rear12ms" "r30_coursework_rollbar_rear12ms" `
    "$fea\r30_fusion_final\rear_n28_l6_12ms_positive" "r30_fusion_final/rear_n28_l6_12ms_positive"
& $py -I "$here\build_thermal.py" "$stl\20261209_205402" "$stl\20261209_202905" `
    "$cfd.cas.h5" "$cfd.dat.h5" "${cfd}_result.json" "$tmp\thermal.json"
& $py -I "$here\build_baseline.py" "$stl\20261209_205402" "$tmp\thermal.json"
& $py -I "$here\pack.py" "$tmp\impact.json" "$tmp\thermal.json" "$here\..\simulation-data.js"
