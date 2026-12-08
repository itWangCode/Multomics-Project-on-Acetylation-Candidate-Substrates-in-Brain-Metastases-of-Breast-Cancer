"""One-time path adapters after the auditable BCMC directory migration."""
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
CODE=ROOT/"code/legacy"


def main():
    for path in CODE.glob("*.R"):
        if path.name=="00_common.R":continue
        text=path.read_text(encoding="utf-8")
        text=text.replace('file.path(PROJ, "temp"','file.path(TEMP')
        text=text.replace("data/ST/","data/spatial/coad/raw/")
        text=text.replace("data/GEO/","data/single_cell/coad/raw/" if "scRNA" in path.name else "data/bulk/coad/raw/")
        path.write_text(text,encoding="utf-8")
    for path in CODE.glob("*.py"):
        text=path.read_text(encoding="utf-8").replace("Path(__file__).resolve().parents[1]","Path(__file__).resolve().parents[2]")
        text=text.replace('PROJ / "temp"','PROJ / "results" / "legacy" / "_cache"')
        for stage in ("06_ST","05_scRNA","04_AIScore","figures","00_wechat"):
            text=text.replace(f'PROJ / "results" / "{stage}"',f'PROJ / "results" / "legacy" / "{stage}"')
        if path.name=="40_make_fig_composites.py":text=text.replace('RES = PROJ / "results"','RES = PROJ / "results" / "legacy"')
        text=text.replace('Path(PROJ) / "data")','Path(PROJ) / "data/pathology/coad/raw")')
        text=text.replace('Path(PROJ) / "data/legacy"','Path(PROJ) / "data/pathology/coad/raw"')
        text=text.replace('Path.cwd())).resolve()','Path(__file__).resolve().parents[2])).resolve()')
        path.write_text(text,encoding="utf-8")
    (CODE/"run_all.R").write_text('''# Compatibility entrypoint: audited COAD only. Full supported modalities: code/run_pipeline.py
argv <- commandArgs(FALSE)
script <- sub("^--file=", "", argv[grepl("^--file=", argv)])
root <- normalizePath(file.path(dirname(script), "..", ".."), winslash="/")
Sys.setenv(BCMC_PROJECT_ROOT=root, BCMC_COMMON_R=file.path(root,"code","legacy","00_common.R"))
.libPaths(c(file.path(root,"environment","R-library"),.libPaths()))
message("Running audited COAD; all supported modalities use python code/run_pipeline.py")
source(file.path(root,"code","audit_bulk","audit_cohort_integrity.R"),encoding="UTF-8")
source(file.path(root,"code","audit_bulk","run_coad_validation.R"),encoding="UTF-8")
''',encoding="utf-8")
    # The old segmented downloader embedded an author-machine proxy and used cmd
    # string concatenation. Keep the compatible filename with a safe simple entry.
    (CODE/"_fetch_gse236581_resume.ps1").write_text('''param([string]$Proxy = '')
$ErrorActionPreference = 'Stop'
$projectRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..\\..'))
$targetDir = [IO.Path]::GetFullPath((Join-Path $projectRoot 'data\\single_cell\\coad\\raw\\GSE236581'))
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
''',encoding="utf-8")
    print("Legacy layout adapters installed; no data changed")


if __name__=="__main__":main()
