; Inno Setup script - builds AzDebyeSetup.exe (run build_windows.bat first)
[Setup]
AppName=AzDebye
AppVersion=1.5
AppPublisher=Azam
DefaultDirName={autopf}\AzDebye
DefaultGroupName=AzDebye
OutputBaseFilename=AzDebyeSetup
SetupIconFile=icon.ico
WizardStyle=modern
Compression=lzma
SolidCompression=yes
[Files]
Source: "dist\AzDebye\*"; DestDir: "{app}"; Flags: recursesubdirs
Source: "examples\*"; DestDir: "{app}\examples"
[Icons]
Name: "{group}\AzDebye"; Filename: "{app}\AzDebye.exe"
Name: "{commondesktop}\AzDebye"; Filename: "{app}\AzDebye.exe"
[Run]
Filename: "{app}\AzDebye.exe"; Description: "Start AzDebye"; Flags: nowait postinstall skipifsilent
