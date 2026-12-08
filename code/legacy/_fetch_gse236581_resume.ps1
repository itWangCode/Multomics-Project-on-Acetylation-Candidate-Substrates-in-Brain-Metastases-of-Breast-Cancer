param([string]$Proxy = '')
$ErrorActionPreference = 'Stop'
$projectRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..\..'))
$targetDir = [IO.Path]::GetFullPath((Join-Path $projectRoot 'data\single_cell\coad\raw\GSE236581'))
if (-not $targetDir.StartsWith($projectRoot + [IO.Path]::DirectorySeparatorChar)) { throw 'Invalid workspace path' }
New-Item -ItemType Directory -Path $targetDir -Force | Out-Null
$finalPath = Join-Path $targetDir 'GSE236581_counts.mtx.gz'
$partialPath = $finalPath + '.part'
$expectedBytes = 4232498668
if ((Test-Path -LiteralPath $finalPath) -and (Get-Item -LiteralPath $finalPath).Length -eq $expectedBytes) {
 Write-Host 'Complete file already exists; use code/single_cell/verify_gse236581.py for full integrity validation.'
 exit 0
}
if ((Test-Path -LiteralPath $finalPath) -and -not (Test-Path -LiteralPath $partialPath)) { Move-Item -LiteralPath $finalPath -Destination $partialPath }
$downloadArgs = @('-L','--fail','--retry','3','--continue-at','-','--output',$partialPath,'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE236nnn/GSE236581/suppl/GSE236581_counts.mtx.gz')
if ($Proxy) { $downloadArgs = @('-L','--proxy',$Proxy) + $downloadArgs[1..($downloadArgs.Length-1)] }
& curl.exe @downloadArgs
if ($LASTEXITCODE -ne 0) { throw 'Download failed; partial file retained.' }
if ((Get-Item -LiteralPath $partialPath).Length -ne $expectedBytes) { throw 'Incomplete download; partial retained.' }
if (Test-Path -LiteralPath $finalPath) { throw 'Refusing overwrite of final file.' }
Move-Item -LiteralPath $partialPath -Destination $finalPath
Write-Host 'Download complete; run full gzip/matrix integrity verification before analysis.'
