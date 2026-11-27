// Exercise the candidate through one live Shiny session and retain the served CSV bytes.
import fs from 'node:fs/promises';
import path from 'node:path';
import assert from 'node:assert/strict';
import puppeteer from 'puppeteer-core';

const [url, out] = process.argv.slice(2);
await fs.mkdir(out, {recursive: true});
const browser = await puppeteer.launch({executablePath: '/usr/bin/google-chrome', headless: true,
  args: ['--no-sandbox','--disable-dev-shm-usage','--use-angle=swiftshader','--enable-unsafe-swiftshader']});
const page = await browser.newPage();
page.setDefaultTimeout(90000);
await page.setViewport({width: 1560, height: 1000});
const report = {};
async function tab(name) {
  await page.$eval('#tabs a[data-value="'+name+'"]', a => a.click());
  await page.waitForFunction(n => document.querySelector('#tabs li.active a')?.dataset.value === n, {}, name);
}
async function graph(id) {
  await page.waitForFunction(id => document.getElementById(id)?.data?.some(t => t.x?.length || t.y?.length), {}, id);
}
async function download(id) {
  await page.waitForSelector('#'+id);
  await page.evaluate(id => Shiny.setInputValue('.clientdata_output_'+id+'_hidden', false, {priority:'event'}), id);
  await page.waitForFunction(id => document.getElementById(id)?.getAttribute('href')?.includes('/download/'), {}, id);
  const csv = await page.$eval('#'+id, async a => {
    const r = await fetch(a.href);
    if (!r.ok || !r.headers.get('content-disposition')) throw Error('Download '+r.status+' '+a.id);
    return r.text();
  });
  assert.ok(csv.trim().split('\n').length > 1);
  const lines = csv.trim().split('\n').filter(line => line.trim() && !line.startsWith('#'));
  assert.doesNotMatch(lines[0], /(?:GADA|IA2A|ZnT8A|mIAA|t1d_duration|n_aab)/i);
  await fs.writeFile(path.join(out,id+'.csv'), csv);
  return lines.length-1;
}
async function check(name, fn) {
  try { report[name] = await fn() ?? true; } catch(e) { report[name] = {error:String(e)}; }
  console.log(name, JSON.stringify(report[name]));
  await fs.writeFile(path.join(out,'checks.json'), JSON.stringify(report,null,2));
}
try {
  await page.goto(url, {waitUntil:'domcontentloaded'});
  await page.waitForSelector('#tabs a');
  await check('Plot', async () => {await tab('Plot'); await graph('plot-plt'); return await download('plot-dl_summary');});
  await check('Spatial', async () => {await tab('Spatial'); await graph('spatial-leiden_umap'); return await download('spatial-download_spatial');});
  await check('Trajectory', async () => {await tab('Trajectory'); await graph('traj-traj_umap_donor');
    const key = await page.$eval('#traj-traj_umap_donor', gd => {
      const data = gd.data.find(t => t.meta?.trajectory_role === 'islet' && t.key?.length);
      gd.emit('plotly_click',{points:[{curveNumber:gd.data.indexOf(data),pointNumber:0,data}]});
      return data.key[0].split('|').pop();
    });
    await page.waitForFunction(k => document.querySelector('#traj-segmentation_viewer_panel')?.innerText.includes(k), {}, key);
    await page.waitForSelector('#islet_segmentation_view img');
    const umap = await download('traj-dl_umap_csv');
    assert.equal(umap,4853);
    await page.$eval('#traj-paga_show_layout', b => {if (!b.checked) b.click();});
    const paga=await download('traj-dl_paga_csv');
    assert.equal(paga,4853);
    return {selected:key, umap, paga};
  });
  await check('Viewer', async () => {await tab('Viewer'); const layers=[];
    for(const [layer,expected] of [['cd31',[2]],['cd34',[3]],['comparison',[4,5,6]]]) {
      const selector='#viewer-vascular_layer input[value="'+layer+'"]';
      await page.waitForSelector(selector); await page.$eval(selector, e=>e.click());
      await page.waitForFunction(indices => {
        const w=document.querySelector('#viewer-avivator_viewer')?.contentWindow;
        if (!w) return false;
        const q=new URL(w.location.href).searchParams, cfg=q.get('channel_config');
        return q.get('image_url')?.includes('vascular_') && cfg &&
          JSON.stringify(JSON.parse(atob(cfg)).primaryChannels.filter(x=>x.visible).map(x=>x.index))===JSON.stringify(indices) &&
          w.document.querySelector('canvas')?.width > 0;
      },{},expected); layers.push(layer);
    }
    return {layers,donors:await download('viewer-dl_vascular'),regions:await download('viewer-dl_vascular_regions'),cells:await download('viewer-dl_vascular_distances')};
  });
  await check('Statistics', async () => {await tab('Statistics'); await page.$eval('#stats-run_tests',b=>b.click()); return await download('stats-download_stats');});
  await check('Inflammation', async () => {await tab('Inflammation'); return await download('inflam-dl_cohort');});
} finally { await browser.close(); }
if (Object.values(report).some(x=>x?.error)) process.exitCode=1;
