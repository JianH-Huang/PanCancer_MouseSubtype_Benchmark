/* Run with node. Exercise the shipped HTML's filter, table and download code. */
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const file = path.resolve(__dirname, '../offline_atlas/PanCancer_MouseSubtype_Atlas.html');
const html = fs.readFileSync(file, 'utf8');
const data = JSON.parse(html.match(/const DATA = (.*);\n/)[1]);
assert.match(html, /<option value="eligible" selected>/);
const controls = Object.fromEntries(['scope','search','cancer','subtype'].map(k => ['mf-' + k, {value:''}]));
controls['mf-scope'].value = 'eligible';
const table = {};
let download;
const ctx = vm.createContext({DATA:data, Blob, URL:{createObjectURL:b=>{download=b;return 'blob:test';}},
    document:{getElementById:k=>controls[k], querySelector:()=>table, createElement:()=>({click(){}})}});
const functions = html.slice(html.indexOf('let filteredModels'), html.indexOf('function renderParadoxes'));
vm.runInContext(functions,ctx);
function render(cancer, subtype, query='', scope='eligible') {
    for (const [key,value] of Object.entries({cancer,subtype,search:query,scope})) controls['mf-'+key].value=value;
    vm.runInContext('renderModelTable()',ctx);
    return vm.runInContext('filteredModels',ctx);
}
async function check(){
    const subtypes = [...new Set(data.models.map(r=>r.cancer+' '+r.subtype))];
    assert.equal(subtypes.length,19);
    for (const pair of subtypes) {
        const [c,s] = pair.split(' ');
        const eligible = render(c,s);
        assert.ok(eligible.every(r=>r.eligible));
        assert.equal(eligible[0].eligible_rank,1);
        const all = render(c,s,'','all');
        assert.ok(all.filter(r=>!r.eligible).every(r=>r.eligible_rank===null && r.exclusion_reason.length>0));
        for (const row of eligible) {
            const visible = render(c,s,row.model);
            assert.equal(visible.find(r=>r.model===row.model && r.cohort===row.cohort && r.site===row.site && r.model_type===row.model_type).eligible_rank,row.eligible_rank);
        }
    }
    assert.equal(render('HCC','iC2').filter(r=>r.eligible_rank===1).length,2);
    assert.equal(render('BRCA','LumB').filter(r=>r.eligible_rank===1).length,3);
    assert.equal(render('LUAD','TRU')[0].cohort,'GSE84447');
    assert.equal(render('LUAD','TRU','Normal_Lung').length,0);
    const normals = render('LUAD','TRU','Normal_Lung','all');
    assert.ok(normals.length>0 && normals.every(r=>!r.eligible));
    assert.match(table.innerHTML,/Normal tissue/);
    vm.runInContext('exportCSV()',ctx);
    const csv=await download.text();
    assert.match(csv,/eligible,eligible_rank,exclusion_reason,input_units,score_units/);
    assert.match(csv,/"false","","(?:[^"]*Normal tissue[^"]*)"/);
    assert.equal(csv.trim().split('\n').length,1+normals.length);
    console.log('Verified shipped filters, persistent ranks, ties and CSV export across 19 subtypes.');
}
check().catch(err=>{console.error(err);process.exitCode=1;});
