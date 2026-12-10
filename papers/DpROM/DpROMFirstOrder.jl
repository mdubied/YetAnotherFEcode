# DpROMFirstOrder
#
# First-order variant of red_stiff_tensors_defects (YetAnotherFEcode,
# papers/DpROM/DpROM.jl, formulations N1 and N1t). It assembles only the tensors used
# by the PROM-based optimisation, which evaluates the PROM at xi = 0 of the
# current mesh and uses first-order shape sensitivities:
#   nominal:      K2n, K3n, K4n       (+ one volume copy per shape parameter)
#   first order:  K3d, K4d, K5d       (no volume copies: used only in d2f/dxi2)
# The second-order tensors K4dd, K5dd, K6dd are not assembled. The element
# tensors are those of element_tensor_N1 / element_tensor_N1t without the
# dd terms (N1t: K4d without the L31 terms, K5d = 0); the helper
# functions (shape function derivatives, constant matrices, volume
# divergence) are taken from the DpROM module.
#
# Last modified: 02/12/2026, Mathieu Dubied, ETH Zurich

module DpROMFirstOrder

using Dates
using TensorOperations
using LinearAlgebra
import DpROM

export red_stiff_tensors_defects_first_order

function red_stiff_tensors_defects_first_order(formulation, volume, elements, nodes, connectivity, C, V, U, XGauss, WGauss)
    time1 = now()

    # useful dimensions
    nD = size(nodes,2)
    nel = size(elements,1)
    ndofs = size(connectivity,2)
    nw = length(WGauss)
    nv = size(V,2)
    nu = size(U,2)

    G_FUN = DpROM.Gselector(nD,ndofs)
    if formulation == "N1"
        element_tensor = element_tensor_N1_first_order
    elseif formulation == "N1T"
        element_tensor = element_tensor_N1t_first_order
    else
        error("DpROMFirstOrder: formulation N1 or N1T only")
    end
    if nD==3
        L1, L2, L31, H = DpROM.constantMatrices3D()
        compute_defect_divergence = DpROM.compute_defect_divergence_3D
    elseif nD==2
        L1, L2, L31, H = DpROM.constantMatrices2D()
        compute_defect_divergence = DpROM.compute_defect_divergence_2D
    end

    # initialize tensors (nominal ones with a volume copy per parameter)
    nc = volume==1 ? nu+1 : 1
    K2n = [zeros(nv,nv)       for _ in 1:1, _ in 1:nc]
    K3n = [zeros(nv,nv,nv)    for _ in 1:1, _ in 1:nc]
    K4n = [zeros(nv,nv,nv,nv) for _ in 1:1, _ in 1:nc]
    K3d = zeros(nv,nv,nu)
    K4d = zeros(nv,nv,nu,nv)
    K5d = zeros(nv,nv,nv,nu,nv)

    # cycle over all the elements
    for e in 1:nel
        el_nodes = elements[e,:]        # IDs of the element nodes
        el_dofs  = connectivity[e,:]    # IDs of the element dofs
        xyz = nodes[el_nodes,:]         # element's coordinates x, y, z
        Ve = V[el_dofs,:]               # projection basis (element's dofs)
        Ue = U[el_dofs,:]               # shape variations (element's dofs)

        # cycle over Gauss quadrature points (integration over volume)
        for i in 1:nw
            ISO = XGauss[:,i]
            w = WGauss[i]
            G, detJ = G_FUN(ISO,xyz)
            CwJ = C .* (w * detJ);
            K2nE, K3dE, K3nE, K4dE, K4nE, K5dE = element_tensor(G,CwJ,H,L1,L2,L31,Ve,Ue)
            K2n[1] .+= K2nE
            K3n[1] .+= K3nE
            K4n[1] .+= K4nE
            K3d    .+= K3dE
            K4d    .+= K4dE
            K5d    .+= K5dE

            # volume change (1 copy of the nominal tensors per parameter)
            if volume==1
                for dd in 2 : (nu+1)
                    def_div = compute_defect_divergence(G, Ue[:,dd-1]);
                    K2n[dd] .+= K2nE .* def_div
                    K3n[dd] .+= K3nE .* def_div
                    K4n[dd] .+= K4nE .* def_div
                end
            end
        end
    end
    time2 = now()
    time3 = time2 - time1
    totaltime = time3.value
    K2n, K3d, K3n, K4d, K4n, K5d, totaltime;
end

# element_tensor_N1 of DpROM.jl without the second-order terms (K4dd, K5dd, K6dd)
function element_tensor_N1_first_order(G,C,H,L1,L2,L31,V,U)
    GHC = G'*H'*C
    CHG = C*H*G;
    @tensoropt begin
        K2n[I,J] := V[II,I]*G[i,II]*H[j,i]*C[j,k]*H[k,l]*G[l,JJ]*V[JJ,J];
        K3d[I,J,K] := V[II,I]*G[i,II]*(H[j,i]*C[j,k]*L2[k,l,a]*G[a,KK]*U[KK,K] + L2[j,i,a]*G[a,KK]*U[KK,K]*C[j,k]*H[k,l])*G[l,JJ]*V[JJ,J];
        K3n[I,J,K] := 0.5*V[II,I]*GHC[II,i]*L1[i,j,l]*G[l,KK]*V[KK,K]*G[j,JJ]*V[JJ,J] + V[II,I]*G[i,II]*L1[j,i,k]*G[k,KK]*V[KK,K]*CHG[j,JJ]*V[JJ,J];
        K4d[I,J,K,L] := V[II,I]*G[i,II]*(0.5*L2[j,i,a]*G[a,KK]*U[KK,K]*C[j,k]*L1[k,l,b]*G[b,LL]*V[LL,L] + L1[j,i,a]*G[a,LL]*V[LL,L]*C[j,k]*L2[k,l,b]*G[b,KK]*U[KK,K] + 2.0*L31[j,i,a,b]*G[b,KK]*U[KK,K]*G[a,LL]*V[LL,L]*C[j,k]*H[k,l] + H[j,i]*C[j,k]*L31[k,l,a,b]*G[b,KK]*U[KK,K]*G[a,LL]*V[LL,L])*G[l,JJ]*V[JJ,J];
        K4n[I,J,K,L] := 0.5*V[II,I]*G[i,II]*L1[j,i,k]*G[k,JJ]*V[JJ,J] *C[j,l]* L1[l,m,n]*G[n,KK]*V[KK,K]*G[m,LL]*V[LL,L];
        K5d[I,J,K,L,M] := V[II,I]*G[i,II]*(L1[j,i,a]*G[a,KK]*V[KK,K]*C[j,k]*L31[k,l,b,c]*G[c,LL]*U[LL,L]*G[b,MM]*V[MM,M] + L31[j,i,a,b]*G[b,LL]*U[LL,L]*G[a,KK]*V[KK,K]*C[j,k]*L1[k,l,c]*G[c,MM]*V[MM,M])*G[l,JJ]*V[JJ,J];
    end
    K2n, K3d, K3n, K4d, K4n, K5d
end

# element_tensor_N1t of DpROM.jl without the second-order terms (K4dd):
# K4d without the L31 terms, K5d = 0
function element_tensor_N1t_first_order(G,C,H,L1,L2,L31,V,U)
    GHC = G'*H'*C
    CHG = C*H*G;
    @tensoropt begin
        K2n[I,J] := V[II,I]*G[i,II]*H[j,i]*C[j,k]*H[k,l]*G[l,JJ]*V[JJ,J];
        K3d[I,J,K] := V[II,I]*G[i,II]*(H[j,i]*C[j,k]*L2[k,l,a]*G[a,KK]*U[KK,K] + L2[j,i,a]*G[a,KK]*U[KK,K]*C[j,k]*H[k,l])*G[l,JJ]*V[JJ,J];
        K3n[I,J,K] := 0.5*V[II,I]*GHC[II,i]*L1[i,j,l]*G[l,KK]*V[KK,K]*G[j,JJ]*V[JJ,J] + V[II,I]*G[i,II]*L1[j,i,k]*G[k,KK]*V[KK,K]*CHG[j,JJ]*V[JJ,J];
        K4d[I,J,K,L] := V[II,I]*G[i,II]*( 0.5*L2[j,i,a]*G[a,KK]*U[KK,K]*C[j,k]*L1[k,l,b]*G[b,LL]*V[LL,L] + L1[j,i,a]*G[a,LL]*V[LL,L]*C[j,k]*L2[k,l,b]*G[b,KK]*U[KK,K] )*G[l,JJ]*V[JJ,J];
        K4n[I,J,K,L] := 0.5*V[II,I]*G[i,II]*L1[j,i,k]*G[k,JJ]*V[JJ,J] *C[j,l]* L1[l,m,n]*G[n,KK]*V[KK,K]*G[m,LL]*V[LL,L];
    end
    nv = size(V,2)
    nu = size(U,2)
    K5d = zeros(nv,nv,nv,nu,nv)
    K2n, K3d, K3n, K4d, K4n, K5d
end

end
