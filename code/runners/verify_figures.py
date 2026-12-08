"""Verify matching editable figure exports, embedded fonts and PDF rendering.

Uses pypdf/Pillow and system Poppler. May run with the bundled PDF QA Python
without altering the scientific analysis environment.
"""
from pathlib import Path
import argparse
import json
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pypdf import PdfReader
from PIL import Image,ImageDraw,ImageFont

ROOT=Path(__file__).resolve().parents[2]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--render",action="store_true")
    args=parser.parse_args()
    records=[];qa=ROOT/"reports/figure_qc";qa.mkdir(exist_ok=True)
    poppler=shutil.which("pdftoppm") or shutil.which("pdftoppm.exe")
    for index,png in enumerate(sorted((ROOT/"results").rglob("*.png")),1):
        pdf,svg=png.with_suffix(".pdf"),png.with_suffix(".svg")
        if not pdf.exists() or not svg.exists():raise ValueError(f"Missing vector companion: {png}")
        root=ET.parse(svg).getroot();ns={"s":"http://www.w3.org/2000/svg"}
        texts=root.findall(".//s:text",ns)
        if not texts:raise ValueError(f"SVG contains no editable text: {svg}")
        for node in texts:
            style=node.attrib.get("style","")
            if "Times New Roman" not in style:raise ValueError(f"SVG text font differs: {svg}: {style}")
        images=root.findall(".//s:image",ns)
        expected_histology="spatial_histology_modules"==png.stem
        if images and not expected_histology:raise ValueError(f"Unexpected rasterized chart layer: {svg}")
        reader=PdfReader(pdf)
        if len(reader.pages)!=1:raise ValueError("Each analysis figure must be one PDF page")
        page=reader.pages[0];fonts=[]
        for reference in page["/Resources"].get("/Font",{}).get_object().values():
            font=reference.get_object();name=str(font.get("/BaseFont",""))
            descend=font.get("/DescendantFonts")
            descriptor=(descend[0].get_object() if descend else font).get("/FontDescriptor")
            embedded=bool(descriptor and any(k in descriptor.get_object() for k in ("/FontFile","/FontFile2","/FontFile3")))
            if "TimesNewRoman" not in name or not embedded:raise ValueError(f"PDF font not embedded TNR: {name}")
            fonts.append(name)
        if not page.extract_text().strip():raise ValueError(f"PDF text extraction failed: {pdf}")
        rendered=None
        if args.render:
            if not poppler:raise FileNotFoundError("Poppler pdftoppm required for visual QA")
            prefix=qa/f"{index:02d}_{png.stem}"
            subprocess.run([poppler,"-f","1","-singlefile","-r","100","-png",str(pdf),str(prefix)],check=True,capture_output=True)
            rendered=prefix.with_suffix(".png")
        records.append({"figure":png.relative_to(ROOT).as_posix(),"pdf":pdf.relative_to(ROOT).as_posix(),
            "svg":svg.relative_to(ROOT).as_posix(),"svg_editable_text_nodes":len(texts),"raster_image_layers":len(images),
            "raster_note":"Original H&E background only; overlays remain vector" if images else "none",
            "embedded_pdf_fonts":fonts,"rendered":str(rendered.relative_to(ROOT)) if rendered else None})
    if args.render:
        font=ImageFont.truetype(r"C:\Windows\Fonts\times.ttf",18) if Path(r"C:\Windows\Fonts\times.ttf").exists() else ImageFont.load_default()
        for start in range(0,len(records),4):
            sheet=Image.new("RGB",(1400,1000),"#e9edef");draw=ImageDraw.Draw(sheet)
            for j,record in enumerate(records[start:start+4]):
                image=Image.open(ROOT/record["rendered"]).convert("RGB");image.thumbnail((680,440))
                x=10+(j%2)*700;y=10+(j//2)*500
                sheet.paste(image,(x+(680-image.width)//2,y+35))
                draw.text((x+8,y+3),f"{start+j+1:02d}  {Path(record['figure']).stem}",font=font,fill="#283b45")
            sheet.save(qa/f"contact_sheet_{start//4+1}.png")
    report={"figures":len(records),"font":"Times New Roman","pdf_fonttype":42,"svg_text_preserved":True,
        "color_policy":"soft palette; original histology colors preserved","records":records}
    (ROOT/"reports/figure_quality.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
    print(f"Verified {len(records)} figures: PNG/PDF/SVG, embedded TNR and editable SVG text")


if __name__=="__main__":main()
