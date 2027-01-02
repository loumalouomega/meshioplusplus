function e = exodus_info(info)
%EXODUS_INFO  Copy an Exodus format side channel.
%   E = mio.exodus_info(INFO) returns a struct with
%     info_records  n x 1 cell of strings
%     qa_records    n x 1 struct array, one per producing code: name,
%                   version, date and time
%     assemblies    n x 1 struct array: name, id, type (what the members
%                   are, as Exodus codes it: 1 element blocks, 2 node sets,
%                   3 side sets, 16 assemblies) and members (their names,
%                   a cell)
%   mio.write_with_info writes all three back from the handle itself. The
%   copy remains valid after the handle is released.

    e = meshioplusplus_mex('mio_exodus_info', info);
end
