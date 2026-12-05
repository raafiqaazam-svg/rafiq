BUILD THE SETUP.EXE ON GITHUB (no Python needed on your PC)
1. github.com > New repository > name "dcstudio" > Create.
2. "uploading an existing file": drag in ALL files of this folder EXCEPT the .github folder
   (debye_callaway_gui.py, debye_callaway_tool.py, installer.iss, icon.ico and the examples folder). Commit.
3. Add file > Create new file. In the name box type:  .github/workflows/build-windows.yml
   Paste the full text of build-windows.yml into it. Commit.
4. Open the Actions tab > "Build Windows Setup" > Run workflow. Wait ~10 minutes (green tick).
5. Open the finished run > Artifacts > AzDebyeSetup > download. Unzip -> AzDebyeSetup.exe. Double-click to install.

v1.7
- Graph 1: neutral legend keys (the old black keys matched no line), smooth model curve through the fitted temperatures, thicker default model line.
- Free licence (AGPL-3.0), README, data provenance and the paper's figure and validation scripts (folder paper/).
- New examples: SnSe (digitized from Su et al.) and Bi2Te2.7Se0.3 readings (Chen et al.). The Bi2Te3 example is marked DUMMY.

v1.6
- Options: switch for the minimum-kappa floor (Cahill glass / diffuson). If measured kappa_L is below it the model is pinned and R2 is negative; switch it OFF.
- Origin project files (.opj/.opju) are recognised and explained (export the worksheets to Excel).
- Ag2Se: warning for data above ~400 K (beta -> alpha transition at ~407 K).
- Stronger warning when a sample has fewer than 6 temperature points.
- Example examples/Ag2Se_real_data_Jiang2026_transcribed.xlsx: 5 samples x 5 points transcribed from the authors' Origin worksheets
  (Jiang et al., Sci. Technol. Adv. Mater. 27, 2641882, dataset DOI 10.48505/nims.6231, CC BY 4.0); sigma derived as PF/S^2.
