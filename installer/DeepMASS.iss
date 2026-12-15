#define MyAppName "DeepMASS"
#define MyAppVersion "2.1.0"
#define MyAppPublisher "Hongchao Ji"
#define MyAppExeName "DeepMASS.exe"

[Setup]
AppId={{8F3D8C4E-5B7A-4E21-9D6F-2A1B7C9E4D01}
AppName={#MyAppName}
AppVersion={#MyAppVersion}
AppPublisher={#MyAppPublisher}
DefaultDirName={localappdata}\Programs\DeepMASS
DefaultGroupName=DeepMASS
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
OutputDir=..\dist
OutputBaseFilename=DeepMASS_Setup_v2.1.0
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
SetupIconFile=..\deepmass\gui\resources\favicon.ico
UninstallDisplayIcon={app}\{#MyAppExeName}

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Files]
Source: "..\dist\DeepMASS.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\README.md"; DestDir: "{app}"; Flags: ignoreversion
Source: "..\LICENSE"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{group}\DeepMASS"; Filename: "{app}\{#MyAppExeName}"
Name: "{autodesktop}\DeepMASS"; Filename: "{app}\{#MyAppExeName}"
Name: "{group}\Uninstall DeepMASS"; Filename: "{uninstallexe}"

[Run]
Filename: "{app}\{#MyAppExeName}"; Description: "Launch DeepMASS"; Flags: nowait postinstall skipifsilent
