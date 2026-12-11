export async function hidePolymerGaps(viewer) {
  const manager = viewer.plugin.managers.structure;
  for (const structure of manager.hierarchy.current.structures) {
    for (const component of structure.components) {
      for (const repr of component.representations) {
        const params = repr.cell.transform.params;
        if (params.type.name !== 'cartoon') continue;
        const visuals = repr.cell.obj.data.repr.props.visuals;
        if (!visuals.includes('polymer-gap')) continue;
        await manager.component.updateRepresentations([component], repr, {
          ...params,
          type: {
            ...params.type,
            params: { ...params.type.params, visuals: visuals.filter(visual => visual !== 'polymer-gap') },
          },
        });
      }
    }
  }
}
