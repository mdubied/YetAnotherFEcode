% residual_ROM_beam
%
% Synthax:
% [r, drdqdd, drdqd, drdq, c0] = residual_ROM_beam(q, qd, qdd, t, RC)
%
% Description: Residual of the reduced equations of motion of the clamped
% beam (ROM or PROM at the nominal shape)
%       r = M_V*qdd + C_V*qd + F_V(q) - f_V
% with F_V given by the reduced stiffness tensors, and its Jacobians, in
% the format of ImplicitNewmark (as residual_nonlinear.m, used by the beam FOM).
%
% INPUTS:
% (1) q, qd, qdd:   reduced displacement, velocity, acceleration
% (2) t:            time (unused, constant load)
% (3) RC:           case ROM from ROM_case_beam.m
%
% OUTPUTS:
% (1) r:            residual
% (2) drdqdd:       M_V
% (3) drdqd:        C_V
% (4) drdq:         reduced tangent stiffness
% (5) c0:           residual normalisation used by ImplicitNewmark
%
% Last modified: 30/11/2026, Mathieu Dubied, ETH Zurich

function [r, drdqdd, drdqd, drdq, c0] = residual_ROM_beam(q, qd, qdd, t, RC) %#ok<INUSL>

    T = RC.tensors;
    [K, F] = tensors_KF(T.Q2, T.Q3, T.Q4, T.Q3t, T.Q4t, q);

    F_inertial = RC.M*qdd;
    F_damping  = RC.C*qd;
    r = F_inertial + F_damping + F - RC.f;

    drdqdd = RC.M;
    drdqd  = RC.C;
    drdq   = K;
    c0 = norm(F_inertial) + norm(F_damping) + norm(F) + norm(RC.f);
end
