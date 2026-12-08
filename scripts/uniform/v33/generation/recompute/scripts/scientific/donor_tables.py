"""Regenerate object counts, signed boundary distances, final spatial cells and membership drilldowns."""
from cohort import *
import time
from verify_final_state import verify_memberships,verify_counts,verify_geometry,exclusions,PUBLIC,CONTEXT
from image_edges import image_edge
POLICY=jd(roots.REPO/'app/shiny_app/config/v33_cell_labels.json')
RADII=(20,100,250)
def corrected_neighbourhoods(tag,objects,geo,skip):
    """On an image whose field the run corrects, measure again the 20, 100 and 250 µm neighbourhoods of every object
    that reaches the removed margin of the field, by apply_edges.py's method on its served outline (image_edge.py
    neighbourhoods). An object whose neighbourhood lies within the corrected field keeps its values; the audit's field
    must reproduce its stored completeness. skip: objects measured on another outline."""
    audit,_,dx,dy=image_edge.fields(roots.EDGE_AUDIT,tag);field,_,_,_=image_edges.fields(tag)
    ids=objects.index.difference(pd.Index(skip));g=shapely.from_wkb(geo.loc[ids,'core_wkb'].to_numpy())
    before=image_edge.neighbourhoods(g,audit,dx,dy);after=image_edge.neighbourhoods(g,field,dx,dy);changed=set()
    for radius in RADII:
        (w0,o0,c0),(w1,o1,c1)=before[radius],after[radius]
        assert np.array_equal(w0,w1) and np.array_equal(c0,objects.loc[ids,f'neighborhood_complete_{radius}'].astype(bool).to_numpy()),(tag,radius)
        assert (o1<=o0+np.maximum(1e-7,w0*1e-12)).all(),(tag,radius,'the corrected field adds area')
        hit=(o0-o1)>np.maximum(1e-7,w0*1e-12)
        for name,values in [('requested_area',w1),('observed_area',o1)]:objects.loc[ids[hit],f'neighborhood_{name}_{radius}_um2']=values[hit]
        objects.loc[ids[hit],f'neighborhood_complete_{radius}']=c1[hit];changed|=set(ids[hit])
    return objects,sorted(changed)
def edited_neighbourhoods(tag,objects,geo,ids):
    field,_,dx,dy=image_edges.fields(tag)
    shapes=shapely.from_wkb(geo.loc[ids,'core_wkb'].to_numpy())
    for radius,(wanted,observed,complete) in image_edge.neighbourhoods(shapes,field,dx,dy).items():
        objects.loc[ids,f'neighborhood_requested_area_{radius}_um2']=wanted
        objects.loc[ids,f'neighborhood_observed_area_{radius}_um2']=observed
        objects.loc[ids,f'neighborhood_complete_{radius}']=complete
def reshape_features(tag,objects,geo,members,reshaped):
    """Measure a reshaped Single on its cell outline, as instanseg_restored/build_scientific_tables.add_features measures
    a new core: area, the edge flags of its cell and its outline against the 5 µm inset, and the 20, 100 and 250 µm
    neighbourhoods. Its completeness is the object call's: the image edge decides it on the served outline (owner,
    2026-12-08), and the call checked that the cell outline does not reach the edge either. Stop if a flag disagrees."""
    field,inset,dx,dy=image_edges.fields(tag)
    edge=image_edges.outside(tag).to_frame('outside_visible_inset')
    core=members.loc[members.region.eq('core')&members.endocrine_object_uuid.isin(reshaped)].set_index('endocrine_object_uuid').cell_uuid
    assert core.index.value_counts().reindex(reshaped).eq(1).all(),tag
    for uid in reshaped:
        g=shapely.from_wkb(geo.at[uid,'core_wkb'])
        np.testing.assert_allclose(g.area*dx*dy,geo.at[uid,'core_area_um2'],rtol=1e-12)
        flags=dict(corrected_edge_member_cell=bool(edge.at[core[uid],'outside_visible_inset']),corrected_outline_crosses_inset=not inset.covers(g))
        assert not any(flags.values()),(tag,uid,'a reshaped Single crosses the 5 µm inset')
        objects.at[uid,'core_area_um2']=geo.at[uid,'core_area_um2']
        for k,v in flags.items():objects.at[uid,k]=v
        for radius in (20,100,250):
            buf=g.buffer(radius/dx,quad_segs=16);wanted=buf.area*dx*dy;observed=buf.intersection(field).area*dx*dy
            objects.at[uid,f'neighborhood_requested_area_{radius}_um2']=wanted
            objects.at[uid,f'neighborhood_observed_area_{radius}_um2']=observed
            objects.at[uid,f'neighborhood_complete_{radius}']=(wanted-observed)<=max(1e-7,wanted*1e-12)
    assert objects.loc[reshaped,'corrected_core_complete'].astype(bool).all(),(tag,'a reshaped Single is no longer complete')
    return objects
def launch(tag):
    tick=time.monotonic();f=tag+'.parquet';j=tag+'.json'
    ageom=jd(NEW/'anatomy_receipts'/j);roster=ageom['retired'];m=read(NEW/'memberships'/f)
    # The object call removes objects without a qualifying cell and gives the others their final class and name.
    reclassed=ageom.get('class_changes',[]);dead=roster+ageom.get('unclassed',[])
    reshaped=ageom.get('singles_given_their_cell_outline',[]);edge=ageom.get('core_completeness_changes',[])
    ring_changed=object_calls.geometry_changed(tag)
    assert edge==object_calls.edge_changed(tag)
    corrected=tag in image_edges.corrected()
    edited=bool(dead) or bool(reclassed) or bool(reshaped) or bool(edge) or bool(ring_changed) or corrected
    # apply() also gives every object its final completeness: the image edge decides it (owner, 2026-12-08).
    geo=read(NEW/'geometry'/f);cells=read(NEW/'inventory'/f);objects=object_calls.apply(tag,read(OLD/'objects'/f).drop(index=roster))
    assert cells.index.is_unique and geo.index.equals(objects.index)
    if ring_changed:
        objects.loc[ring_changed,'core_area_um2']=geo.loc[ring_changed,'core_area_um2']
    contour_edits=sorted(set(ring_changed)-set(reshaped))
    if contour_edits:edited_neighbourhoods(tag,objects,geo,contour_edits)
    if reshaped:objects=reshape_features(tag,objects,geo,m,reshaped)
    # The run's image edge: on an image whose field it corrects, the edge flags of the objects (apply()), their
    # neighbourhoods, and the counts of the objects holding a cell that is no longer an analysis cell change.
    hoods,fell=[],pd.Index([])
    if corrected:
        objects,hoods=corrected_neighbourhoods(tag,objects,geo,reshaped+contour_edits)
        fell=image_edges.newly_ineligible(read(OLD/'inventory'/f,list(image_edges.FLAGS)),cells[list(image_edges.FLAGS)])
    touched={region:sorted(set(m.loc[m.region.eq(region)&m.cell_uuid.isin(fell),'endocrine_object_uuid'])) for region in ['core','peri']}
    imaged=set(object_calls.edge_flags_changed(tag))|set(hoods)|set(touched['core'])|set(touched['peri'])
    nearest=nearest_islets(geo,np.mean(native_calibration(tag)))
    for name in nearest:objects[name]=nearest.loc[objects.index,name]
    type_counts(objects,m,cells);exclude_undetermined_from_named_counts(objects,m,cells);broad_counts(objects,m,cells)
    pre_all=read(OLD/'objects'/f);pre=pre_all.loc[objects.index]
    delta=bytag(DELTA/'membership_delta.parquet',tag)
    # Unchanged objects keep their non-distance features; a changed Islet outline can affect other objects' distances.
    nearest_cols=list(nearest)
    nearest_changed=objects.index[
        objects[nearest_cols].fillna("").astype(str).ne(pre[nearest_cols].fillna("").astype(str)).any(axis=1)]
    same=objects.index.difference(pd.Index(sorted(set(delta.endocrine_object_uuid)|set(reclassed)|set(reshaped)
                                                    |set(edge)|set(ring_changed)|imaged|set(nearest_changed))))
    islets_before=set(pre_all.index[pre_all.new_class.eq('Islet')]);islets_after=set(objects.index[objects.new_class.eq('Islet')])
    retained_islets=sorted(islets_before&islets_after)
    old_cores=read(OLD/'geometry'/f,['core_wkb']).loc[retained_islets,'core_wkb']
    retained_islets_unchanged=old_cores.equals(geo.loc[retained_islets,'core_wkb'])
    rest=[c for c in objects.columns if c not in nearest_cols]
    pd.testing.assert_frame_equal(objects.loc[same,rest],pre.loc[same,rest],check_dtype=False,check_exact=False,atol=1e-10,rtol=1e-12)
    if retained_islets_unchanged and islets_after<=islets_before:
        lost=islets_before-islets_after
        stable=same[~(pre.loc[same,'nearest_centroid_islet_uuid'].isin(lost)|pre.loc[same,'nearest_edge_islet_uuid'].isin(lost)).to_numpy()]
        pd.testing.assert_frame_equal(objects.loc[stable,nearest_cols],pre.loc[stable,nearest_cols],check_dtype=False,check_exact=False,atol=1e-10,rtol=1e-12)
    phys=int(cells.edge_adjusted_physical_eligible.sum());nuc=int(cells.edge_adjusted_nucleus_eligible.sum())
    verify_counts(cells,objects,m,POLICY)
    # Owner, 2026-12-07: a counted Single holds exactly one cell, its one qualifying endocrine cell.
    counted_singles=[uid for uid in object_calls.counted(tag) if objects.at[uid,'new_class']=='EndocrineSingle']
    assert objects.loc[counted_singles,'reviewed_core_cells_all'].eq(1).all(),(tag,'a counted Single holds more than one cell')
    retired,removed_cells=exclusions(tag,DEP/'endocrine-retirements/final-rims')
    verify_memberships(cells,objects,m,retired|set(dead),removed_cells)
    save(objects,NEW/'objects'/f);print('OBJECTS',tag,len(objects),flush=True)
    with GATE_IO: spatial=image_edges.refresh(read(OLD/'spatial_cells'/f),tag);dist=read(OLD/'signed_distances'/f)
    assert dist.index.equals(spatial.index) and spatial.index.equals(cells.index)
    old_sig=jd(OLD/'signed_distances'/j)
    assert sha(OLD/'signed_distances'/f)==old_sig['values_sha256'] and source_hash(dist)==old_sig['inputs']
    for col in PARENT:spatial[col]=cells[col]
    for name in ['x_um','y_um']:pd.testing.assert_series_equal(dist[name],spatial[name])
    before=dist.signed_dist.to_numpy(copy=True)
    stable_islet_sign=dist.assigned_core_uuid.isin(islets_before).eq(cells.assigned_core_uuid.isin(islets_after))
    dist['assigned_core_uuid']=cells.assigned_core_uuid
    count_changed=0
    if edited:
        pts=shapely.points(dist[['x_um','y_um']].to_numpy()/.3774)
        for name,classes in [('signed_dist',['Islet','EndocrineCluster']),('signed_dist_islet',['Islet'])]:
            prim=uniform_signed_distance(geo,pts,dist.assigned_core_uuid,classes)
            alt=calculate(pts,geo.loc[geo.new_class.isin(classes)],dist.assigned_core_uuid)
            np.testing.assert_allclose(prim,alt,rtol=0,atol=1e-7)
            if name=='signed_dist_islet' and retained_islets_unchanged and islets_before==islets_after:
                np.testing.assert_allclose(dist.loc[stable_islet_sign,name],prim[stable_islet_sign.to_numpy()],rtol=0,atol=1e-7)
            dist[name]=prim;spatial[name]=prim
        count_changed=int((np.abs(before-dist.signed_dist)>1e-7).sum())
    else:
        assert ageom['geometry_sha256']==old_sig['geometry_sha256'] and source_hash(dist)==old_sig['inputs']
    for name in ['signed_dist','signed_dist_islet']:np.testing.assert_allclose(dist[name],spatial[name],rtol=0,atol=1e-7)
    maybe_save(dist,NEW/'signed_distances'/f,OLD/'signed_distances'/f,edited)
    proof=dict(donor=tag,points=len(dist),geometry_sha256=ageom['geometry_sha256'],values_sha256=sha(NEW/'signed_distances'/f),inputs=source_hash(dist),parent_values_sha256=old_sig['values_sha256'],changed_boundary_distances=count_changed)
    writej(NEW/'signed_distances'/j,proof)
    with GATE_IO:maybe_save(spatial,NEW/'spatial_cells'/f,OLD/'spatial_cells'/f,edited)
    old_drill=read(OLD/'drilldown'/f)
    drill=m.rename(columns={'endocrine_object_uuid':'object_id'}).copy()
    drill['object_name']=drill.object_id.map(objects.new_name);drill['object_class']=drill.object_id.map(objects.new_class)
    for reference in [spatial,cells]:
        cols=reference.columns.intersection(old_drill.columns).difference(drill.columns)
        if len(cols):drill=drill.join(reference[cols],on='cell_uuid',validate='many_to_one')
    drill=drill.loc[:,old_drill.columns]
    if not edited:
        pd.testing.assert_frame_equal(drill,old_drill,check_dtype=False,check_index_type=False)
    maybe_save(drill,NEW/'drilldown'/f,OLD/'drilldown'/f,edited,False)
    receipt=dict(donor=tag,public_vocabulary_sha256=sha(REPO/'app/shiny_app/config/v33_cell_labels.json'),source_ready_sha256=sha(TYP/'READY.json'),source_geometry_sha256=ageom['geometry_sha256'],input_inventory=ageom['inventory_sha256'],physical=phys,nuclear=nuc,objects=len(objects),cells=len(cells),eligible_pairs=int(objects.eligible_pair_current.sum()),memberships=len(m),changed_labels=0,retired=roster,all_cores_associated=bool(objects.reviewed_core_cells_all.gt(0).all()),changed_boundary_distances=count_changed,elapsed_seconds=time.monotonic()-tick)
    if not object_calls.served():receipt.update(unclassed=ageom['unclassed'],class_changes=reclassed,singles_given_their_cell_outline=reshaped,acquisition_edge_cut=object_calls.edge_cut(tag),core_completeness_changes=edge)
    if corrected:receipt.update(image_edge=dict(record_sha256=image_edges.record_sha256(),cells_newly_ineligible=len(fell),
        edge_flags_changed=object_calls.edge_flags_changed(tag),neighbourhoods_measured_again=hoods,
        objects_with_newly_ineligible_intra_cells=touched['core'],objects_with_newly_ineligible_peri_cells=touched['peri']))
    receipt['files_sha256']={k:sha(NEW/k/f) for k in ['inventory','memberships','spatial_cells','signed_distances','drilldown','geometry','structure_context','structure_coverage','objects']}
    writej(NEW/'receipts'/j,receipt);print('TABLES',tag,count_changed,flush=True)
    return receipt
if __name__=='__main__':
    ctx=multiprocessing.get_context('fork');GATE_IO=ctx.Semaphore(2)
    tags=sorted(TBASE['donors'],key=lambda t:t not in set(ROSTER.donor))
    with ProcessPoolExecutor(8,mp_context=ctx,initializer=init) as pool:list(pool.map(launch,tags))
