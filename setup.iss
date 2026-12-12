[Setup]
AppId={{8E9B3F21-4C7A-4D82-9A1E-5B6C7D8E9F01}
AppName=Biyoinformatik Asistani
AppVersion=2.0
AppPublisher=Biyoinformatik Asistani
DefaultDirName={localappdata}\BiyoinformatikAsistani
DefaultGroupName=Biyoinformatik Asistani
PrivilegesRequired=lowest
OutputDir=installer_out
OutputBaseFilename=Biyoinformatik_Asistani_Setup
Compression=lzma2/fast
SolidCompression=yes
WizardStyle=modern
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible

[Languages]
Name: "turkish"; MessagesFile: "compiler:Languages\Turkish.isl"
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "dist\BiyoinformatikAsistani\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\Biyoinformatik Asistani"; Filename: "{app}\BiyoinformatikAsistani.exe"
Name: "{group}\Biyoinformatik Asistani Kaldir"; Filename: "{uninstallexe}"
Name: "{autodesktop}\Biyoinformatik Asistani"; Filename: "{app}\BiyoinformatikAsistani.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\BiyoinformatikAsistani.exe"; Description: "Biyoinformatik Asistani uygulamasini simdi baslat"; Flags: nowait postinstall skipifsilent
