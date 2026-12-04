; Inno Setup script - builds DebyeCallawaySetup.exe (run build_windows.bat first)
[Setup]
AppName=Debye-Callaway Studio
AppVersion=1.2
DefaultDirName={autopf}\DebyeCallawayStudio
DefaultGroupName=Debye-Callaway Studio
OutputBaseFilename=DebyeCallawaySetup
SetupIconFile=icon.ico
WizardStyle=modern
Compression=lzma
SolidCompression=yes
[Files]
Source: "dist\DebyeCallawayStudio\*"; DestDir: "{app}"; Flags: recursesubdirs
Source: "examples\*"; DestDir: "{app}\examples"
[Icons]
Name: "{group}\Debye-Callaway Studio"; Filename: "{app}\DebyeCallawayStudio.exe"
Name: "{commondesktop}\Debye-Callaway Studio"; Filename: "{app}\DebyeCallawayStudio.exe"
[Run]
Filename: "{app}\DebyeCallawayStudio.exe"; Description: "Start Debye-Callaway Studio"; Flags: nowait postinstall skipifsilent
