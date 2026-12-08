; Compile with Inno Setup 6: ISCC /DBundleDir="...\GovindeGeneEditor" this-file.iss
#ifndef BundleDir
  #error Supply /DBundleDir pointing to the verified application folder.
#endif
#define AppVersion "0.9.0-preview.69"
[Setup]
AppId={{4FC080BF-A748-4263-AC33-041B17CDDBA3}
AppName=Govinde Gene Editor
AppVersion={#AppVersion}
DefaultDirName={localappdata}\Programs\Govinde Gene Editor
DefaultGroupName=Govinde Gene Editor
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
OutputDir=..\dist\installer
OutputBaseFilename=GovindeGeneEditor-{#AppVersion}-Setup
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
UninstallDisplayIcon={app}\GovindeGeneEditor.exe
CloseApplications=yes
RestartApplications=no
[Tasks]
Name: "desktopicon"; Description: "Create a desktop shortcut"; Flags: unchecked
[Files]
Source: "{#BundleDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs
[Icons]
Name: "{group}\Govinde Gene Editor"; Filename: "{app}\GovindeGeneEditor.exe"
Name: "{autodesktop}\Govinde Gene Editor"; Filename: "{app}\GovindeGeneEditor.exe"; Tasks: desktopicon
[Run]
Filename: "{app}\GovindeGeneEditor.exe"; Description: "Launch Govinde Gene Editor"; Flags: nowait postinstall skipifsilent
