BUILD THE SETUP.EXE ON GITHUB (no Python needed on your PC)
1. github.com > New repository > name "dcstudio" > Create.
2. "uploading an existing file": drag in ALL files of this folder EXCEPT the .github folder
   (debye_callaway_gui.py, debye_callaway_tool.py, installer.iss, icon.ico and the examples folder). Commit.
3. Add file > Create new file. In the name box type:  .github/workflows/build-windows.yml
   Paste the full text of build-windows.yml into it. Commit.
4. Open the Actions tab > "Build Windows Setup" > Run workflow. Wait ~10 minutes (green tick).
5. Open the finished run > Artifacts > DebyeCallawaySetup > download. Unzip -> DebyeCallawaySetup.exe. Double-click to install.
