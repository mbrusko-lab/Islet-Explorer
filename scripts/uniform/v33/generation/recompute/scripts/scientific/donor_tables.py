"""Regenerate object counts, signed boundary distances, final spatial cells and membership drilldowns."""
from cohort import *
import time
from verify_final_state import verify_memberships,verify_counts,verify_geometry,exclusions,PUBLIC,CONTEXT
POLICY=jd(roots.REPO/'app/shiny_app/config/v33_cell_labels.json')
def launch(tag):
    tick=time.monotonic();f=tag+'.parquet';j=tag+'.json'
    ageom=jd(NEW/'anatomy_receipts'/j);dead=ageom['retired'];m=read(NEW/'memberships'/f)
    geo=read(NEW/'geometry'/f);cells=read(NEW/'inventory'/f);objects=read(OLD/'objects'/f).drop(index=dead)
    assert cells.index.is_unique and geo.index.equals(objects.index)
    nearest=nearest_islets(geo,np.mean(native_calibration(tag)))
    for name in nearest:objects[name]=nearest.loc[objects.index,name]
    type_counts(objects,m,cells);exclude_undetermined_from_named_counts(objects,m,cells);broad_counts(objects,m,cells)
    pre=read(OLD/'objects'/f).loc[objects.index]
    delta=bytag(DELTA/'membership_delta.parquet',tag)
    same=objects.index.difference(delta.loc[delta.action.eq('add'),'endocrine_object_uuid'])
    pd.testing.assert_frame_equal(objects.loc[same],pre.loc[same],check_dtype=False,check_exact=False,atol=1e-10,rtol=1e-12)
    phys=int(cells.edge_adjusted_physical_eligible.sum());nuc=int(cells.edge_adjusted_nucleus_eligible.sum())
    verify_counts(cells,objects,m,POLICY)
    retired,removed_cells=exclusions(tag,DEP/'endocrine-retirements/final-rims')
    verify_memberships(cells,objects,m,retired|set(dead),removed_cells)
    save(objects,NEW/'objects'/f);print('OBJECTS',tag,len(objects),flush=True)
    with GATE_IO: spatial=read(OLD/'spatial_cells'/f);dist=read(OLD/'signed_distances'/f)
    assert dist.index.equals(spatial.index) and spatial.index.equals(cells.index)
    old_sig=jd(OLD/'signed_distances'/j)
    assert sha(OLD/'signed_distances'/f)==old_sig['values_sha256'] and source_hash(dist)==old_sig['inputs']
    for col in PARENT:spatial[col]=cells[col]
    for name in ['x_um','y_um']:pd.testing.assert_series_equal(dist[name],spatial[name])
    before=dist.signed_dist.to_numpy(copy=True);dist['assigned_core_uuid']=cells.assigned_core_uuid
    count_changed=0
    if dead:
        pts=shapely.points(dist[['x_um','y_um']].to_numpy()/.3774)
        for name,classes in [('signed_dist',['Islet','EndocrineCluster']),('signed_dist_islet',['Islet'])]:
            prim=uniform_signed_distance(geo,pts,dist.assigned_core_uuid,classes)
            alt=calculate(pts,geo.loc[geo.new_class.isin(classes)],dist.assigned_core_uuid)
            np.testing.assert_allclose(prim,alt,rtol=0,atol=1e-7)
            if name=='signed_dist_islet':np.testing.assert_allclose(dist[name],prim,rtol=0,atol=1e-7)
            dist[name]=prim;spatial[name]=prim
        count_changed=int((np.abs(before-dist.signed_dist)>1e-7).sum())
    else:
        assert ageom['geometry_sha256']==old_sig['geometry_sha256'] and source_hash(dist)==old_sig['inputs']
    for name in ['signed_dist','signed_dist_islet']:np.testing.assert_allclose(dist[name],spatial[name],rtol=0,atol=1e-7)
    maybe_save(dist,NEW/'signed_distances'/f,OLD/'signed_distances'/f,bool(dead))
    proof=dict(donor=tag,points=len(dist),geometry_sha256=ageom['geometry_sha256'],values_sha256=sha(NEW/'signed_distances'/f),inputs=source_hash(dist),parent_values_sha256=old_sig['values_sha256'],changed_boundary_distances=count_changed)
    writej(NEW/'signed_distances'/j,proof)
    with GATE_IO:maybe_save(spatial,NEW/'spatial_cells'/f,OLD/'spatial_cells'/f,bool(dead))
    old_drill=read(OLD/'drilldown'/f)
    drill=m.rename(columns={'endocrine_object_uuid':'object_id'}).copy()
    drill['object_name']=drill.object_id.map(objects.new_name);drill['object_class']=drill.object_id.map(objects.new_class)
    for reference in [spatial,cells]:
        cols=reference.columns.intersection(old_drill.columns).difference(drill.columns)
        if len(cols):drill=drill.join(reference[cols],on='cell_uuid',validate='many_to_one')
    drill=drill.loc[:,old_drill.columns]
    if not dead:
        pd.testing.assert_frame_equal(drill,old_drill,check_dtype=False,check_index_type=False)
    maybe_save(drill,NEW/'drilldown'/f,OLD/'drilldown'/f,bool(dead),False)
    receipt=dict(donor=tag,public_vocabulary_sha256=sha(REPO/'app/shiny_app/config/v33_cell_labels.json'),source_ready_sha256=sha(TYP/'READY.json'),source_geometry_sha256=ageom['geometry_sha256'],input_inventory=ageom['inventory_sha256'],physical=phys,nuclear=nuc,objects=len(objects),cells=len(cells),eligible_pairs=int(objects.eligible_pair_current.sum()),memberships=len(m),changed_labels=0,retired=dead,all_cores_associated=bool(objects.reviewed_core_cells_all.gt(0).all()),changed_boundary_distances=count_changed,elapsed_seconds=time.monotonic()-tick)
    receipt['files_sha256']={k:sha(NEW/k/f) for k in ['inventory','memberships','spatial_cells','signed_distances','drilldown','geometry','structure_context','structure_coverage','objects']}
    writej(NEW/'receipts'/j,receipt);print('TABLES',tag,count_changed,flush=True)
    return receipt
if __name__=='__main__':
    ctx=multiprocessing.get_context('fork');GATE_IO=ctx.Semaphore(2)
    tags=sorted(TBASE['donors'],key=lambda t:t not in set(ROSTER.donor))
    with ProcessPoolExecutor(8,mp_context=ctx,initializer=init) as pool:list(pool.map(launch,tags))
