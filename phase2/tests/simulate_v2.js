// ทดสอบตรรกะ JavaScript ในหน้า GENBANK_DOWNLOADER_v2.html โดยไม่ต้องต่ออินเทอร์เน็ต
// รันด้วย:  node tests/simulate_v2.js
const fs=require('fs');
let html=fs.readFileSync(require('path').join(__dirname,'..','GENBANK_DOWNLOADER_v2.html'),'utf8');
let js=html.slice(html.indexOf('<script>')+8, html.lastIndexOf('</script>'));
const store={email:{value:'a@b.ac.th'},apikey:{value:'KEY'},maxlen:{value:'20000'},
 log:{textContent:''},fill:{style:{}},status:{textContent:''},after:{style:{}},
 test:{},start:{},save:{},save2:{},stop:{},bar:{}};
global.document={getElementById:id=>store[id]||(store[id]={style:{},value:'',textContent:''}),
 createElement:()=>({click(){},set href(v){},set download(v){}})};
global.alert=m=>console.log('ALERT',m);
let saved={};
global.Blob=class{constructor(a){this.t=a.join('');}};
global.URL={createObjectURL:b=>{saved[Object.keys(saved).length]=b.t;return 'blob:'}};
const {DOMParser}=require(require('path').join(__dirname,'minidom.js')); global.DOMParser=DOMParser;
let calls=[];
global.fetch=async(url,opt)=>{
  if(opt!==undefined) throw new Error('ส่งอ็อบเจกต์เข้า fetch — ผิด!');
  calls.push(url);
  const term=decodeURIComponent(url);
  if(url.includes('esearch')){
    // จำลอง: ชื่อที่มี "melanostictus" มี 3 เรคคอร์ด ชื่ออื่นมี 0
    const n = /melanostictus|inthanon/.test(term) ? 3 : 0;
    return {ok:true,text:async()=>`<?xml version="1.0"?><eSearchResult><Count>${n}</Count><WebEnv>W1</WebEnv><QueryKey>1</QueryKey></eSearchResult>`};
  }
  return {ok:true,text:async()=>`<?xml version="1.0"?><GBSet>
<GBSeq><GBSeq_primary-accession>A1</GBSeq_primary-accession><GBSeq_length>658</GBSeq_length>
<GBSeq_definition>test COI gene</GBSeq_definition><GBSeq_organism>Some organism</GBSeq_organism>
<GBSeq_feature-table><GBFeature><GBFeature_key>source</GBFeature_key><GBFeature_quals>
<GBQualifier><GBQualifier_name>country</GBQualifier_name><GBQualifier_value>Thailand</GBQualifier_value></GBQualifier>
</GBFeature_quals></GBFeature></GBSeq_feature-table><GBSeq_sequence>acgt</GBSeq_sequence></GBSeq>
<GBSeq><GBSeq_primary-accession>A2</GBSeq_primary-accession><GBSeq_length>90000</GBSeq_length>
<GBSeq_definition>too long</GBSeq_definition><GBSeq_organism>X</GBSeq_organism></GBSeq>
</GBSet>`};
};
eval(js+'\nglobal.__rows=()=>rows; global.__counts=()=>counts; global.__pairs=()=>PAIRS;');
(async()=>{
  store.test.onclick();
  await new Promise(r=>setTimeout(r,15000));
  const rows=global.__rows(), counts=global.__counts(), pairs=global.__pairs();
  const t=(c,m)=>console.log((c?'PASS ':'FAIL ')+m);
  console.log('\n--- log ---'); console.log(store.log.textContent);
  t(pairs.length===814, 'ฝังคู่ชื่อครบ 814 (ได้ '+pairs.length+')');
  t(pairs.every(p=>!p[0].includes('(')), 'ไม่มีชื่อรูปสกุลย่อยหลงเหลือ');
  t(counts.length===20, 'บันทึกจำนวนต่อชื่อครบ 20 ชื่อ (ได้ '+counts.length+')');
  t(rows.length>0, 'ได้เรคคอร์ด '+rows.length);
  t(rows.every(r=>r.search_name && r.accepted_name), 'ทุกเรคคอร์ดมี search_name และ accepted_name');
  t(rows.every(r=>r.length_bp<=20000), 'ตัดเรคคอร์ดที่ยาวเกินเพดานออก');
  const one=rows[0];
  t(one.accepted_name===pairs.find(p=>p[0]===one.search_name)[1],
    'accepted_name ตรงกับคู่ที่กำหนดไว้ ('+one.search_name+' -> '+one.accepted_name+')');
  const esearchCalls=calls.filter(c=>c.includes('esearch')).length;
  t(esearchCalls===20, 'ค้นทีละชื่อ = 20 คำขอ esearch (ได้ '+esearchCalls+')');
  t(calls[0].includes('%5BOrganism%5D')&&calls[0].includes('SLEN'), 'คำค้นมี Organism และ SLEN');
  store.save.onclick();
  await new Promise(r=>setTimeout(r,300));
  t(Object.values(saved).length===1, 'ปุ่มที่ 3 บันทึกไฟล์เดียว');
  store.save2.onclick();
  await new Promise(r=>setTimeout(r,300));
  const csvs=Object.values(saved);
  t(csvs.length===2, 'ปุ่มที่ 4 บันทึกไฟล์ที่สอง (รวม '+csvs.length+')');
  const c2=csvs[1].replace(/^\ufeff/,'').split('\n');
  t(c2.length===21, 'ตารางจำนวนต่อชื่อมี 20 แถว + หัวตาราง (ได้ '+c2.length+')');
  console.log('ตัวอย่างแถวในตารางจำนวน:', c2[1]);
  const h1=csvs[0].replace(/^\ufeff/,'').split('\n')[0];
  t(h1.endsWith('search_name,accepted_name'), 'ไฟล์หลักมีคอลัมน์ search_name/accepted_name');
  console.log('หัวตารางไฟล์หลัก:', h1);
  console.log('หัวตารางไฟล์นับ  :', csvs[1].replace(/^\ufeff/,'').split('\n')[0]);
  process.exit(0);
})();
