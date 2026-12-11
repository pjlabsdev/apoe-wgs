# apoe-wgs Start for Windows: double-click apoe-wgs-start.bat (or run this file in PowerShell).
# Asks for the input file; drag the file into the window (the path is inserted) or type the path.
# Checks for a new release, runs apoe-wgs
# with a progress display and shows the result.
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8
try { [Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12 } catch {}

$Repo = 'pjlabsdev/apoe-wgs'
$Here = Split-Path -Parent $MyInvocation.MyCommand.Path

# language: APOE_WGS_LANG=de|en wins, otherwise German on a German system, otherwise English
if ($env:APOE_WGS_LANG -like 'de*') { $DE = $true }
elseif ($env:APOE_WGS_LANG -like 'en*') { $DE = $false }
else { $DE = (Get-Culture).TwoLetterISOLanguageName -eq 'de' }
function T([string]$de, [string]$en) { if ($DE) { $de } else { $en } }

# ── display (PJ Labs: gold accent) ───────────────────────────────────────────
$W = 64
function Line([string]$left, [string]$right, [string]$color = 'DarkYellow') {
  $gap = [Math]::Max(1, $W - 2 - $left.Length - $right.Length)
  Write-Host ('  ' + $left) -NoNewline -ForegroundColor $color
  Write-Host ((' ' * $gap) + $right) -ForegroundColor DarkGray
}
function Divider { Write-Host ('  ' + ([string][char]0x2500) * ($W - 2)) -ForegroundColor DarkGray }
function Ok([string]$label, [string]$detail, [string]$time) {
  $l = if ($detail) { "$label  $detail" } else { $label }
  $gap = [Math]::Max(1, $W - 6 - $l.Length - $time.Length)
  Write-Host '    ' -NoNewline; Write-Host ([char]0x2713) -NoNewline -ForegroundColor Green
  Write-Host " $label" -NoNewline
  if ($detail) { Write-Host "  $detail" -NoNewline -ForegroundColor DarkGray }
  Write-Host ((' ' * $gap) + $time) -ForegroundColor DarkGray
}
function Fail([string]$label, [string]$detail) {
  Write-Host '    ' -NoNewline; Write-Host ([char]0x2717 + " $label  $detail") -ForegroundColor Red
}
function Secs($t0) { '{0:N1}s' -f ((Get-Date) - $t0).TotalSeconds }
function Finish([int]$code = 0) {
  Write-Host ''
  Read-Host (T '  Enter zum Schließen' '  Press Enter to close') | Out-Null
  exit $code
}
function Ask([string]$de, [string]$en) {
  Write-Host ''
  Write-Host ('  ' + (T $de $en))
  Write-Host '  > ' -NoNewline -ForegroundColor DarkYellow
  return [Console]::ReadLine()
}
function CleanPath([string]$p) {
  if ($null -eq $p) { return '' }
  $p = $p.Trim()
  if ($p.Length -ge 2 -and (($p.StartsWith('"') -and $p.EndsWith('"')) -or ($p.StartsWith("'") -and $p.EndsWith("'")))) { $p = $p.Substring(1, $p.Length - 2) }
  if ($p.StartsWith('& ')) { $p = CleanPath $p.Substring(2) }
  return $p
}
function AskPath([string]$de, [string]$en, [switch]$AllowEmpty) {
  while ($true) {
    $p = CleanPath (Ask $de $en)
    if ($p -eq '' -and $AllowEmpty) { return '' }
    if ($p -ne '' -and (Test-Path -LiteralPath $p -PathType Leaf)) { return (Resolve-Path -LiteralPath $p).Path }
    Write-Host ('  ' + (T 'Datei nicht gefunden:' 'File not found:') + " $p") -ForegroundColor Red
  }
}
# runs a program with a spinner; returns its exit code (output goes to $WorkLog)
$Frames = @([char]0x280B, [char]0x2819, [char]0x2839, [char]0x2838, [char]0x283C, [char]0x2834, [char]0x2826, [char]0x2827, [char]0x2807, [char]0x280F)
function Quote([string]$a) { if ($a -match '[\s"]') { '"' + ($a -replace '"', '\"') + '"' } else { $a } }
function Step([string]$label, [string]$exe, [string[]]$argv, [string]$log) {
  $p = Start-Process -FilePath $exe -ArgumentList (($argv | ForEach-Object { Quote $_ }) -join ' ') -NoNewWindow -PassThru -RedirectStandardOutput $log -RedirectStandardError "$log.err"
  $i = 0
  while (-not $p.HasExited) {
    Write-Host ("`r    " + $Frames[$i % 10] + " $label   ") -NoNewline -ForegroundColor DarkYellow
    Start-Sleep -Milliseconds 100; $i++
  }
  $p.WaitForExit()
  Write-Host ("`r" + (' ' * ($W + 4)) + "`r") -NoNewline
  if (Test-Path "$log.err") { Get-Content "$log.err" | Add-Content $log; Remove-Item "$log.err" -ErrorAction SilentlyContinue }
  return $p.ExitCode
}
function Download([string]$url, [string]$target) {
  try { Invoke-WebRequest -Uri $url -OutFile $target -UseBasicParsing; return $true } catch { return $false }
}

Clear-Host
$Host.UI.RawUI.WindowTitle = 'apoe-wgs'
Write-Host ''
Line 'apoe-wgs' (Get-Date -Format 'dd.MM.yyyy  HH:mm')
Write-Host ('  ' + (T 'APOE (rs429358, rs7412, ε2/ε3/ε4) aus dem Genom · nur für Forschung (RUO)' 'APOE (rs429358, rs7412, ε2/ε3/ε4) from the genome · research use only (RUO)')) -ForegroundColor DarkGray
Divider

# apoe-wgs.exe: next to this file or in the repository build
$Bin = Join-Path $Here 'apoe-wgs.exe'
$built = Join-Path (Split-Path -Parent $Here) 'target\release\apoe-wgs.exe'
if (-not (Test-Path $Bin) -and (Test-Path $built)) { $Bin = $built }
if (-not (Test-Path $Bin)) {
  # no program (for example the "Source code" ZIP of a release): offer the ready Windows package
  Write-Host ''
  Write-Host ('  ' + (T 'Das Programm apoe-wgs.exe wurde neben dieser Datei nicht gefunden.' 'The apoe-wgs.exe program was not found next to this file.')) -ForegroundColor Red
  Write-Host ('  ' + (T 'Das fertige Programm kann von GitHub geladen werden (apoe-wgs-windows-x86_64.zip, etwa 2 MB).' 'The ready program can be downloaded from GitHub (apoe-wgs-windows-x86_64.zip, about 2 MB).')) -ForegroundColor DarkGray
  $yn = Ask 'Jetzt herunterladen? [J/n]' 'Download it now? [Y/n]'
  $got = $false
  if ($yn -notmatch '^[nN]') {
    $tmp = Join-Path $env:TEMP ('apoe-wgs-fetch-' + [Guid]::NewGuid().ToString('N'))
    New-Item -ItemType Directory -Path $tmp | Out-Null
    $zip = Join-Path $tmp 'apoe-wgs-windows-x86_64.zip'
    $t0 = Get-Date
    Write-Host ''
    if (Download "https://github.com/$Repo/releases/latest/download/apoe-wgs-windows-x86_64.zip" $zip) {
      Ok 'Download' 'apoe-wgs-windows-x86_64.zip' (Secs $t0)
      try {
        Expand-Archive -LiteralPath $zip -DestinationPath (Join-Path $tmp 'x') -Force
        $exe = Get-ChildItem -Path (Join-Path $tmp 'x') -Recurse -Filter 'apoe-wgs.exe' | Select-Object -First 1
        if ($exe) { Copy-Item -LiteralPath $exe.FullName -Destination $Bin -Force; $got = $true }
      } catch { }
    }
    Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
  }
  if (-not $got) {
    Write-Host ('  ' + (T "Das fertige Paket: https://github.com/$Repo/releases/latest (nicht das Quelltext-ZIP). Aus dem Quelltext: cargo build --release" "Ready packages: https://github.com/$Repo/releases/latest (not the source code ZIP). From source: cargo build --release")) -ForegroundColor DarkGray
    Finish 1
  }
  Unblock-File -LiteralPath $Bin -ErrorAction SilentlyContinue
  Ok (T 'Programm' 'Program') ((& $Bin --version) -join ' ') ''
}
Unblock-File -LiteralPath $Bin -ErrorAction SilentlyContinue
$WorkLog = Join-Path $env:TEMP ('apoe-wgs-start-' + [Guid]::NewGuid().ToString('N') + '.log')

# ── update: on every start ask GitHub for the latest release and offer it (APOE_WGS_NO_UPDATE=1 skips) ──
function VerNum([string]$v) {
  $v = ($v -replace '^v', '') -replace '[-+].*$', ''
  $p = $v.Split('.') + @('0', '0', '0')
  return [int64]$p[0] * 100000000 + [int64]$p[1] * 10000 + [int64]$p[2]
}
function Newer([string]$latest, [string]$cur) {
  $a = VerNum $latest; $b = VerNum $cur
  if ($a -gt $b) { return $true }
  return ($a -eq $b -and $cur.Contains('-') -and -not $latest.Contains('-'))
}
if ($env:APOE_WGS_NO_UPDATE -ne '1') {
  try {
    $cur = ((& $Bin --version) -split '\s+')[1]
    $rel = Invoke-RestMethod -Uri "https://api.github.com/repos/$Repo/releases/latest" -TimeoutSec 5 -Headers @{ Accept = 'application/vnd.github+json' }
    $latest = ($rel.tag_name -replace '^v', '')
    if ($latest -and $cur -and (Newer $latest $cur)) {
      Write-Host ''
      Line (T 'Neue Version verfügbar' 'New version available') "$cur -> $latest"
      $yn = Ask 'Jetzt aktualisieren? [j/N]' 'Update now? [y/N]'
      if ($yn -match '^[jJyY]') {
        $tmp = Join-Path $env:TEMP ('apoe-wgs-update-' + [Guid]::NewGuid().ToString('N'))
        New-Item -ItemType Directory -Path $tmp | Out-Null
        $zip = Join-Path $tmp 'apoe-wgs-windows-x86_64.zip'
        $t0 = Get-Date
        Write-Host ''
        if (Download "https://github.com/$Repo/releases/download/v$latest/apoe-wgs-windows-x86_64.zip" $zip) {
          Ok 'Download' 'apoe-wgs-windows-x86_64.zip' (Secs $t0)
          $t0 = Get-Date
          Expand-Archive -LiteralPath $zip -DestinationPath (Join-Path $tmp 'x') -Force
          $exe = Get-ChildItem -Path (Join-Path $tmp 'x') -Recurse -Filter 'apoe-wgs.exe' | Select-Object -First 1
          if ($exe) {
            # everything of the package replaces its copy here; ref\ and other files stay
            Get-ChildItem -LiteralPath $exe.DirectoryName | Copy-Item -Destination $Here -Recurse -Force
            Get-ChildItem -LiteralPath $Here -Recurse | Unblock-File -ErrorAction SilentlyContinue
            Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
            Ok 'Update' $latest (Secs $t0)
            Write-Host ('  ' + (T 'Startet neu …' 'Restarting …')) -ForegroundColor DarkGray
            Start-Sleep -Seconds 1
            $env:APOE_WGS_NO_UPDATE = '1'
            $a = @('-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', (Join-Path $Here 'apoe-wgs-start.ps1'))
            & powershell.exe @a
            exit $LASTEXITCODE
          } else { Fail 'Update' (T 'Programm fehlt im Paket' 'program missing in the package') }
        } else { Fail 'Download' 'apoe-wgs-windows-x86_64.zip' }
        Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
      }
    }
  } catch { }
}

# ── input ─────────────────────────────────────────────────────────────────────
function Stop([string]$msg) { Write-Host "  $msg" -ForegroundColor Red; Finish 1 }
$In = AskPath 'BAM, CRAM oder FASTQ (R1) hier hineinziehen oder Pfad eingeben, dann Enter:' 'Drop a BAM, CRAM or FASTQ (R1) here or enter its path, then press Enter:'
$lower = $In.ToLowerInvariant()
$extra = @(); $In2 = ''
$isFq = $lower -match '\.(fq|fastq)(\.gz)?$'
if ($lower.EndsWith('.bam')) {
  if (-not ((Test-Path "$In.bai") -or (Test-Path ([IO.Path]::ChangeExtension($In, '.bai'))) -or (Test-Path "$In.csi"))) { Stop (T 'Zur BAM fehlt der Index (.bai daneben).' 'The BAM index (.bai) is missing.') }
} elseif ($lower.EndsWith('.cram')) {
  if (-not (Test-Path "$In.crai")) { Stop (T 'Zur CRAM fehlt der Index (.crai daneben).' 'The CRAM index (.crai) is missing.') }
} elseif (-not $isFq) {
  Stop (T 'Unbekanntes Format. Erlaubt sind BAM, CRAM oder FASTQ.' 'Unknown format. Allowed are BAM, CRAM or FASTQ.')
}
if ($true) {
  # CRAM: the GRCh38/GRCh37 reference window apoe-wgs reads is built into the program
  if ($isFq) {
    # R2 by its name (R1 -> R2, _1 -> _2), else asked
    $In2 = ''
    foreach ($c in @(($In -replace '_R1([_.])', '_R2$1'), ($In -replace '_1(\.f(ast)?q)', '_2$1'), ($In -replace '\.R1\.', '.R2.'))) {
      if ($c -ne $In -and (Test-Path -LiteralPath $c -PathType Leaf)) { $In2 = $c; break }
    }
    if ($In2 -eq '') { $In2 = AskPath 'Zweite FASTQ-Datei (R2) hineinziehen:' 'Drop the second FASTQ file (R2):' }
    Write-Host ('  R2: ' + [IO.Path]::GetFileName($In2)) -ForegroundColor DarkGray
    Write-Host ('  ' + (T 'FASTQ: Das Programm liest alle Reads des Genoms, nicht nur die APOE-Region wie bei einer BAM. Das dauert deutlich länger. Weitere Programme braucht es nicht.' 'FASTQ: the program reads every read of the genome, not only the APOE region as with a BAM. This takes much longer. No other programs are needed.')) -ForegroundColor DarkGray
  }
}

$S = [IO.Path]::GetFileName($In)
foreach ($x in @('.fastq.gz', '.fq.gz', '.fastq', '.fq', '.bam', '.cram')) { if ($S.ToLowerInvariant().EndsWith($x)) { $S = $S.Substring(0, $S.Length - $x.Length); break } }
if ($isFq) { $S = $S -replace '_S\d+_L\d{3}_R1_001$', '' -replace '_L\d{3}_R1_001$', '' -replace '_R1_001$', '' -replace '([._])[Rr]?1$', '' }
$S = $S -replace '[^A-Za-z0-9._-]', '_'   # spaces or quotes in a file name break nothing
if ($S -eq '') { $S = 'sample' }
$Downloads = Join-Path $env:USERPROFILE 'Downloads'
$Out = Join-Path $Downloads "apoe-wgs-$S"; $n = 2
while (Test-Path (Join-Path $Out "$S.tsv")) { $Out = Join-Path $Downloads "apoe-wgs-$S-$n"; $n++ }
$Threads = [Environment]::ProcessorCount

Write-Host ''
Divider
Line (T 'Probe' 'Sample') $S 'Gray'
Line (T 'Eingabe' 'Input') ([IO.Path]::GetFileName($In)) 'Gray'
Line (T 'Ausgabe' 'Output') $Out 'Gray'
Line 'Threads' "$Threads" 'Gray'
Divider
Ask 'Start mit Enter (oder Strg-C zum Abbrechen)' 'Press Enter to start (or Ctrl-C to cancel)' | Out-Null
New-Item -ItemType Directory -Path $Out -Force | Out-Null
$Log = Join-Path $Out "$S.log"
$Prefix = Join-Path $Out $S
$Host.UI.RawUI.WindowTitle = "apoe-wgs · $S"
if ($DE) { $env:APOE_WGS_LANG = 'de' } else { $env:APOE_WGS_LANG = 'en' }   # language of the result page PREFIX.html

if ($In2 -ne '') { $argv = @($In, $In2, $Prefix) }
else { $argv = @($In, $Prefix, "$Threads") + $extra }
$Tab = "$Prefix.tsv"

Write-Host ''
$start = Get-Date
$p = Start-Process -FilePath $Bin -ArgumentList (($argv | ForEach-Object { Quote $_ }) -join ' ') -NoNewWindow -PassThru -RedirectStandardOutput "$Log.out" -RedirectStandardError $Log
$i = 0; $phase = 1; $t0 = $start
$RunLog = "$Prefix.log.txt"
$lRead = T 'Reads lesen und ausrichten' 'Reading and aligning reads'; $lGt = T 'Genotypen und Phase' 'Genotypes and phase'
# moves on through the phases the run log has reached; also called after the end
function Advance {
  $txt = if (Test-Path $RunLog) { Get-Content -LiteralPath $RunLog -Raw -ErrorAction SilentlyContinue } else { '' }
  if (-not $txt) { return '' }
  if ($script:phase -eq 1 -and $txt -match '\] end      reads') {
    Write-Host ("`r" + (' ' * ($W + 4)) + "`r") -NoNewline
    $m = [regex]::Match($txt, 'end      reads .*fragments_on_window=(\d+)')
    Ok (T 'Reads gelesen' 'Reads read') $(if ($m.Success) { $m.Groups[1].Value + (T ' Fragmente an APOE' ' fragments at APOE') } else { '' }) (Secs $script:t0)
    $script:phase = 2; $script:t0 = Get-Date
  }
  if ($script:phase -eq 2 -and $txt -match '\] end      genotypes') {
    $m = [regex]::Match($txt, 'decision diplotype APOE: (\S+)')
    Ok $lGt $(if ($m.Success) { $m.Groups[1].Value } else { '' }) (Secs $script:t0)
    $script:phase = 3; $script:t0 = Get-Date
  }
  return $txt
}
while (-not $p.HasExited) {
  $txt = Advance
  $label = switch ($phase) { 1 { $lRead } 2 { $lGt } default { T 'Ergebnis schreiben' 'Writing results' } }
  $prog = ''
  if ($phase -eq 1 -and $txt) { $ms = [regex]::Matches($txt, 'progress reads (\d+)/(\d+)'); if ($ms.Count -gt 0) { $m = $ms[$ms.Count - 1]; $prog = '  ' + [math]::Round(100 * [double]$m.Groups[1].Value / [math]::Max(1, [double]$m.Groups[2].Value)) + ' %' } }
  Write-Host ("`r    " + $Frames[$i % 10] + " $label$prog   ") -NoNewline -ForegroundColor DarkYellow
  Start-Sleep -Milliseconds 120; $i++
}
$p.WaitForExit()
Write-Host ("`r" + (' ' * ($W + 4)) + "`r") -NoNewline
if (Test-Path "$Log.out") { Get-Content "$Log.out" | Add-Content $Log; Remove-Item "$Log.out" -ErrorAction SilentlyContinue }
if ($p.ExitCode -ne 0 -or -not (Test-Path $Tab)) {
  Fail (T 'Abgebrochen' 'Stopped') ''
  Get-Content -LiteralPath $Log -Tail 15 | ForEach-Object { Write-Host "    $_" -ForegroundColor DarkGray }
  Finish 1
}
Advance | Out-Null
Write-Host ''
Line (T 'Fertig' 'Done') (Secs $start) 'Green'
Write-Host ''
$row = Import-Csv -LiteralPath $Tab -Delimiter "`t" | Select-Object -First 1
if ($row) {
  Write-Host ('  {0,-26} {1}  ({2} {3})' -f 'APOE', $row.apoe, (T 'Qualität' 'quality'), $row.apoe_quality)
  if ($row.apoe -eq 'uncertain') { Write-Host ('  {0,-26} {1}' -f (T 'am wahrscheinlichsten' 'most likely'), $row.apoe_best) }
  if ($row.phase_by -ne 'NA') { Write-Host ('  {0,-26} {1}' -f (T 'Phase aus' 'phase from'), $(if ($row.phase_by -eq 'reads') { T 'Reads' 'reads' } else { T 'Bevölkerung (unsicher)' 'population (uncertain)' })) }
  foreach ($n in @('rs429358', 'rs7412')) { Write-Host ('  {0,-26} {1}  ({2} {3}, {4} {5})' -f $n, $row.$n, (T 'Qualität' 'quality'), $row."${n}_gq", (T 'Reads' 'reads'), $row."${n}_depth") }
}
Write-Host ''
Write-Host ('  ' + (T 'uncertain: zu wenige oder widersprüchliche Reads für eine sichere Aussage. Nur für Forschung, keine Diagnose.' 'uncertain: too few or conflicting reads for a certain call. Research use only, not a diagnosis.')) -ForegroundColor DarkGray
Write-Host "  $Out" -ForegroundColor DarkGray
$Host.UI.RawUI.WindowTitle = "apoe-wgs · $S · " + (T 'fertig' 'done')
Invoke-Item -LiteralPath $Out
if (Test-Path "$Prefix.html") { Invoke-Item -LiteralPath "$Prefix.html" }
Finish 0
