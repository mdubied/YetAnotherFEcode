% DpROM_dfdp
%
% Synthax:
% dfdp = DpROM_dfdp(q, T)
%
% Description: Derivative of the reduced internal forces of a DpROM with
% respect to the shape parameters, at the reduced displacement q and at
% xi = 0 (current mesh), including the volume change (VOLUME = 1):
%   dfdp = Q3d.q + Q4d:(q,q) + Q5d:(q,q,q)
%        + sum_j [Q2n{j+1}.q + Q3n{j+1}:(q,q) + Q4n{j+1}:(q,q,q)] e_j
% Same result as der.dfdp of DpROM_derivatives_lightweight.m, but using
% only the first-order tensors, so that it works with the tensors of
% reduced_tensors_DpROM_first_order.m (and of reduced_tensors_DpROM.m).
%
% INPUTS:
% (1) q:        [n x 1] reduced displacement
% (2) T:        DpROM tensors (Q2n, Q3n, Q4n, Q3d, Q4d, Q5d)
%
% OUTPUTS:
% (1) dfdp:     [n x m] derivative of the internal forces w.r.t. xi
%
% Last modified: 02/12/2026, Mathieu Dubied, ETH Zurich

function dfdp = DpROM_dfdp(q, T)

    q = q(:);
    n = numel(q);
    q2 = kron(q, q); q3 = kron(q2, q);
    Q3d = double(T.Q3d{1}); m = numel(Q3d)/n^2;
    Q3d = reshape(Q3d, n, n, m);
    Q4d = reshape(double(T.Q4d{1}), n, n^2, m);
    Q5d = reshape(double(T.Q5d{1}), n, n^3, m);

    dfdp = zeros(n, m);
    for j = 1:m
        dfdp(:, j) = Q3d(:, :, j)*q + Q4d(:, :, j)*q2 + Q5d(:, :, j)*q3;
        if numel(T.Q2n) > j         % volume change
            dfdp(:, j) = dfdp(:, j) + double(T.Q2n{j+1})*q ...
                + reshape(double(T.Q3n{j+1}), n, n^2)*q2 ...
                + reshape(double(T.Q4n{j+1}), n, n^3)*q3;
        end
    end
end
