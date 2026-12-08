import fs from 'node:fs/promises';
import {fileURLToPath} from 'node:url';
import { Workbook, SpreadsheetFile } from '@oai/artifact-tool';

const root = new URL('.', import.meta.url);
const data = JSON.parse(await fs.readFile(new URL('data.json',root),'utf8'));
const wb = Workbook.create();
const sheet = wb.worksheets.add('Original 24');
sheet.showGridLines = false;
sheet.getRange('A1:F25').values = [data.headers,...data.rows];
sheet.getRange('A1:F25').format.font = {name:'Helvetica Neue',size:10,color:'#202020'};
sheet.getRange('A1:F25').format.verticalAlignment = 'center';
sheet.getRange('A2:A25').format.horizontalAlignment = 'left';
sheet.getRange('B2:F25').format.horizontalAlignment = 'right';
sheet.getRange('B2:F25').setNumberFormat('0.00');
sheet.getRange('A1:A25').format.columnWidth = 18;
sheet.getRange('B1:F25').format.columnWidth = 31;
sheet.getRange('A1:F1').format.fill = '#F2F2F2';
sheet.getRange('A1:F1').format.font.bold = true;
sheet.getRange('A1:F1').format.horizontalAlignment = 'center';
sheet.getRange('A1:F1').format.wrapText = true;
sheet.getRange('A1:F1').format.rowHeight = 32;
sheet.getRange('A2:F25').format.rowHeight = 14;
for(let r=2;r<=25;r++) {
  sheet.getRange(`D${r}:F${r}`).formulas = [[`=100-B${r}`,`=100-C${r}`,`=MIN(D${r}:E${r})`]];
}
sheet.freezePanes.freezeRows(1);
wb.recalculate();
for(let i=0;i<24;i++) {
  const actual=sheet.getRange(`A${i+2}:F${i+2}`).values[0];
  if(actual[0]!==data.rows[i][0]) throw Error('Accession mismatch');
  for(let j=1;j<6;j++) if(Math.abs(actual[j]-data.rows[i][j])>.00001) throw Error(`Mismatch ${i},${j}`);
}
console.log((await wb.inspect({kind:'region',sheetId:sheet.name,range:'A1:F4',maxChars:1800,tableMaxCols:6})).ndjson);
const preview=await wb.render({sheetName:sheet.name,range:'A1:F25',scale:1,format:'png'});
await fs.writeFile(new URL('preview.png',root),new Uint8Array(await preview.arrayBuffer()));
const xlsx=await SpreadsheetFile.exportXlsx(wb);
await xlsx.save(fileURLToPath(new URL('original_24.xlsx',root)));
console.log('Verified and exported all 24 rows.');
