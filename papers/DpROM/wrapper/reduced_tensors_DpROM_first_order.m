% reduced_tensors_DpROM_first_order
%
% Synthax:
% tensors = reduced_tensors_DpROM_first_order(myAssembly, elements, V, U, volume, FORMULATION)
%
% Description: First-order variant of reduced_tensors_DpROM.m
% (YetAnotherFEcode, formulation N1 or N1t, Julia): assembles only the tensors
% used by the PROM-based optimisation, which evaluates the PROM at xi = 0 of
% the current mesh and uses first-order shape sensitivities (static or
% trajectory). Not assembled: the second-order tensors Q4dd, Q5dd, Q6dd and
% the volume copies of Q3d, Q4d, Q5d (they only enter d2f/dxi2). The
% returned fields have the same layout as in reduced_tensors_DpROM.m; the
% parametric mass is not computed (see build_ROM_beam.m of AquaROM). Julia
% module: papers/DpROM/DpROMFirstOrder.jl (uses the DpROM module, DpROM.jl).
% The derivative of the internal forces is evaluated with DpROM_dfdp.m.
%
% INPUTS:
% (1) myAssembly:   Assembly of the (shape-varied) mesh
% (2) elements:     [nEl x nNodesPerEl] connectivity
% (3) V:            reduced basis (full or free DOFs)
% (4) U:            shape variations (full or free DOFs)
% (5) volume:       1: integration over the shape-varied volume (as the
%                   fish and the beam, VOLUME = 1), 0: nominal volume
% (6) FORMULATION:  [optional] 'N1' (default, beam) or 'N1t' (fish)
%
% OUTPUTS:
% (1) tensors:      struct with Q2n, Q3n, Q4n (cells, nominal + volume
%                   copies), Q3d, Q4d, Q5d (cells with one entry), Q3t,
%                   Q4t, time, formulation, volume
%
% Last modified: 02/12/2026, Mathieu Dubied, ETH Zurich

function tensors = reduced_tensors_DpROM_first_order(myAssembly, elements, V, U, volume, FORMULATION)

    if nargin < 6, FORMULATION = 'N1'; end
    FORMULATION = upper(FORMULATION);

    t0 = tic;
    nodes    = myAssembly.Mesh.nodes;
    nel      = myAssembly.Mesh.nElements;
    nnodes   = myAssembly.Mesh.nNodes;
    freedofs = myAssembly.Mesh.EBC.unconstrainedDOFs;
    Element  = myAssembly.Mesh.Elements(1).Object;
    XGauss = Element.quadrature.X;
    WGauss = Element.quadrature.W;
    C = Element.initialization.C;
    ndofs = nnodes*size(nodes, 2);

    conn = zeros(nel, length(Element.iDOFs));
    for ee = 1:nel
        conn(ee, :) = myAssembly.Mesh.Elements(ee).Object.iDOFs;
    end
    elements = int64(elements);
    conn = int64(conn);

    % full DOFs displacement vectors
    if size(V, 1) == numel(freedofs)
        u = zeros(ndofs, size(V, 2)); u(freedofs, :) = V; V = u;
    end
    if size(U, 1) == numel(freedofs)
        u = zeros(ndofs, size(U, 2)); u(freedofs, :) = U; U = u;
    end

    % Julia: DpROM.jl and DpROMFirstOrder.jl are in papers/DpROM
    jlPath = fileparts(fileparts(mfilename('fullpath')));
    if ~any(strcmpi(jl.eval('LOAD_PATH'), jlPath))
        jl.eval(['push!(LOAD_PATH, "' strrep(jlPath, '\', '\\') '")']);
    end
    jleval using TensorOperations
    jleval using DpROM
    jleval using DpROMFirstOrder

    % precompile (1 element), then all elements
    jl.call('red_stiff_tensors_defects_first_order', FORMULATION, volume, elements(1, :), ...
        nodes, conn, C, V, U, XGauss, WGauss);
    disp([' REDUCED TENSORS (' FORMULATION ', first order ~ using Julia):'])
    fprintf(' Assembling %d elements ...', nel)
    a = jl.call('red_stiff_tensors_defects_first_order', FORMULATION, volume, elements, ...
        nodes, conn, C, V, U, XGauss, WGauss);
    if isstruct(a)
        a = cellfun(@(k) getfield(a, k), compose('%d', 1:7), 'UniformOutput', false); %#ok<GFLD>
    end

    % unpack (same layout as reduced_tensors_DpROM.m)
    nc = numel(a{1});
    tensors.Q2n = a{1};
    tensors.Q3n = cellfun(@tensor, a{3}, 'UniformOutput', false);
    tensors.Q4n = cellfun(@tensor, a{5}, 'UniformOutput', false);
    tensors.Q3d = {tensor(a{2})};
    tensors.Q4d = {squeeze(permute(tensor(a{4}), [1 2 4 3]))};
    tensors.Q5d = {squeeze(permute(tensor(a{6}), [1 2 3 5 4]))};
    tensors.time = double(a{7})/1000;
    tensors.Q3t = tensors.Q3n{1} + permute(tensors.Q3n{1}, [1 3 2]);
    tensors.Q4t = tensors.Q4n{1} + permute(tensors.Q4n{1}, [1 3 2 4]) + permute(tensors.Q4n{1}, [1 4 2 3]);
    tensors.formulation = FORMULATION;
    tensors.volume = volume;
    fprintf(' %.2f s (%.2f s)\n', toc(t0), tensors.time)
    fprintf(' SIZEs: %d - %d (%d volume copies)\n\n', size(V, 2), size(U, 2), nc - 1)
end
