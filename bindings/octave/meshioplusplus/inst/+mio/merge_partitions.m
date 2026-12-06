function r = merge_partitions(pieces, varargin)
%MERGE_PARTITIONS  Merge the pieces of a decomposition back into one mesh.
%   R = mio.merge_partitions(PIECES) where PIECES is a non-empty cell array of
%   mio.MeshHandle objects, in piece order. Each piece's halo is dropped
%   ('partition:ghost' > 0, or vtkGhostType's DUPLICATECELL bit) and the owned
%   cells are merged by 'global:node_id' / 'global:cell_id', or by the pieces'
%   'partition:original_point_id' / 'partition:original_cell_id'. The result
%   carries 'partition:part'. Options (positional or name/value):
%     'drop_ghosts'  drop each piece's halo first (true)
%   R is a struct: mesh, num_pieces and num_ghost_cells.

    o = mio.internal.opts(varargin, {'drop_ghosts', true}, 'mio.merge_partitions');
    if ~iscell(pieces)
        pieces = num2cell(pieces);
    end
    r = meshioplusplus_mex('mio_merge_partitions', pieces, logical(o.drop_ghosts));
end
