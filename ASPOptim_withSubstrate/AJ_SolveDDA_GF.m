%--------------------------------------------------------------------------
% AJ_SolveDDA_GF
%
% Constructs the full dipole–dipole interaction matrices for the
% discrete-dipole approximation (DDA), including:
%     • D   – free‑space interaction matrix (off‑diagonal terms)
%     • R   – reflected‑field interaction matrix (off‑diagonal terms)
%     • Dia – diagonal self‑terms including radiative correction and
%              substrate‑induced self‑interaction (if enabled)
%
% The routine supports three computational pathways:
%     1. GreenFunction_CylindricalCoord  → Sommerfeld integrals in kρ
%     2. GreenFunction_CartesianCoord    → kx–ky integrals
%     3. Interpolation                   → precomputed Green‑function tables
%
% INPUTS:
%   centers     - N×3 array of dipole positions
%   alphas      - 1×N array of dipole polarizabilities
%   lambda      - Free‑space wavelength
%   eps_back    - Background permittivity
%   comp        - Struct controlling Green‑function evaluation:
%                   comp.ComputationalMethod
%                   comp.solveDDAwithSub
%                   comp.eps
%                   (plus method‑specific fields)
%
% DESCRIPTION:
%   • Computes the background wavenumber k and the factor ω² μ₀ μ ε_back
%     needed for the self‑term Gjj = −(1/(ω² μ ε α)) I.
%
%   • For each dipole j:
%         – Computes the diagonal term Dia(j) from the polarizability.
%         – Computes free‑space Green’s tensor G_free(k→j) for all k.
%         – If substrate coupling is enabled:
%               * Computes reflected Green’s tensor G_ref(j←k) using either
%                 cylindrical, Cartesian, or interpolated Green functions.
%               * Enforces symmetry of the reflected interaction matrix
%                 (upper‑triangle reflection rules).
%
%   • Assembles the 3N×3N block matrices D, R, and Dia from their
%     sliced 9‑component representations.
%
% OUTPUTS:
%   D    - 3N×3N free‑space dipole interaction matrix
%   R    - 3N×3N reflected‑field interaction matrix
%   Dia  - 3N×3N diagonal self‑interaction matrix
%
% NOTES:
%   • The diagonal term includes the standard DDA radiative correction
%     through the polarizability α.
%   • Reflected interactions are only computed for k ≥ j to avoid
%     double‑counting; symmetry is enforced afterward.
%   • The function is parallelized over dipoles when possible (parfor).
%   • All Green‑function routines assume exp(+iωt) time convention.
%
%--------------------------------------------------------------------------
function [D,R,Dia] = AJ_SolveDDA_GF(centers,alphas,lambda,eps_back,comp)

%Constant
c = 2.99792458e8; %m/s
omsqmu = (2*pi*c/lambda)^2*4*pi*1e-7*1*eps_back; %omega^2 * mu0 * mu

%k vector
k_back = 2*pi/lambda*sqrt(eps_back);
numParticles = length(alphas);

%D is the off-dia dipole interaction matrix in free space
D_sliced = zeros(numParticles,numParticles,9);
%R is the off-dia dipole interaction matrix of reflected light
R_sliced = zeros(numParticles,numParticles,9);
%Dia is the dia dipole interaction matrix in free space and reflected light
Dia_sliced = zeros(numParticles,9);

switch comp.ComputationalMethod
    case 'GreenFunction_CylindricalCoord'
     comp.GFWithSub_CylindricalCoord_interptype = 'Point';
     parfor j=1:numParticles
            D_temp = zeros(numParticles,9);
            R_temp = zeros(numParticles,9);
            
            Gjj = -1/(omsqmu*alphas(j)) * eye(3);
            Dia_temp = reshape(Gjj,1,9);
            %Free space green function calculation
            for k=1:numParticles
                G_freespace = FreeSpaceGreenFunction(k_back,centers(k,:),...
                    centers(j,1),centers(j,2),centers(j,3));
                D_temp(k,:) = reshape(G_freespace,1,9);
                %Interaction diple matrix due to reflection
                if comp.solveDDAwithSub
                    if k >= j
                        G_ref = RefGreenFunction(centers(j,:),centers(k,:),...
                            [],[],[],eps_back,lambda,comp);
                    else
                        G_ref = zeros(3,3);
                    end
                        R_temp(k,:) = reshape(G_ref,1,9);
                end
            end
            D_sliced(j,:,:) = D_temp;
            R_sliced(j,:,:) = R_temp;
            Dia_sliced(j,:) = Dia_temp;
        end
        
    case 'GreenFunction_CartesianCoord'
            parfor j=1:numParticles
                D_temp = zeros(numParticles,9);
                R_temp = zeros(numParticles,9);

                Gjj = -1/(omsqmu*alphas(j))*eye(3); 
                %Self-reflection part of diagonal element of D:
                Dia_temp = reshape(Gjj,1,9);
                %Free space green function calculation
                for k=1:numParticles
                    G_freespace = FreeSpaceGreenFunction(k_back,centers(k,:),...
                        centers(j,1),centers(j,2),centers(j,3));
                    D_temp(k,:) = reshape(G_freespace,1,9);
                    % Interaction diple matrix due to reflection
                    if comp.solveDDAwithSub               
                        if k >= j
                            G_ref = RefGreenFunction(centers(j,:),centers(k,:),...
                            [],[],[],eps_back,lambda,comp);
                        else
                            G_ref = zeros(3,3);
                        end
                        R_temp(k,:) = reshape(G_ref,1,9);
                    end
                end
                D_sliced(j,:,:) = D_temp;
                R_sliced(j,:,:) = R_temp;
                Dia_sliced(j,:) = Dia_temp;
            end

 case 'Interpolation'        
        for j = 1:numParticles
            D_temp = zeros(numParticles,9);
            R_temp = zeros(numParticles,9);

            Gjj = -1/(omsqmu*alphas(j))*eye(3); 
            %Self-reflection part of diagonal element of D:      
            Dia_temp = reshape(Gjj,1,9);
            %Free space green function calculation
            for k=1:numParticles
                G_freespace = FreeSpaceGreenFunction(k_back,centers(k,:),...
                    centers(j,1),centers(j,2),centers(j,3));
                D_temp(k,:) = reshape(G_freespace,1,9);
                % Interaction diple matrix due to reflection
                if comp.solveDDAwithSub      
                    Rvec = centers(j,:)-centers(k,:);
                    G_ref = GreenFunsInterpolation(Rvec(1),Rvec(2),centers(j,3),centers(k,3),comp,1);
                    R_temp(k,:) = reshape(G_ref,1,9);
                end
            end
            D_sliced(j,:,:) = D_temp;
            R_sliced(j,:,:) = R_temp;
            Dia_sliced(j,:) = Dia_temp;
        end
end

D = zeros(3*numParticles,3*numParticles);
R = zeros(3*numParticles,3*numParticles);
Dia = zeros(3*numParticles,3*numParticles);

R_sliced(:,:,1) = R_sliced(:,:,1) + transpose(triu(R_sliced(:,:,1),1));
R_sliced(:,:,2) = R_sliced(:,:,2) + transpose(triu(R_sliced(:,:,2),1));
R_sliced(:,:,3) = R_sliced(:,:,3) - transpose(triu(R_sliced(:,:,3),1));
R_sliced(:,:,4) = R_sliced(:,:,4) + transpose(triu(R_sliced(:,:,4),1));
R_sliced(:,:,5) = R_sliced(:,:,5) + transpose(triu(R_sliced(:,:,5),1));
R_sliced(:,:,6) = R_sliced(:,:,6) - transpose(triu(R_sliced(:,:,6),1));
R_sliced(:,:,7) = R_sliced(:,:,7) - transpose(triu(R_sliced(:,:,7),1));
R_sliced(:,:,8) = R_sliced(:,:,8) - transpose(triu(R_sliced(:,:,8),1));
R_sliced(:,:,9) = R_sliced(:,:,9) + transpose(triu(R_sliced(:,:,9),1));


D(1:3:3*numParticles,1:3:3*numParticles) = D_sliced(:,:,1);
D(1:3:3*numParticles,(1:3:3*numParticles)+1) = D_sliced(:,:,4);
D(1:3:3*numParticles,(1:3:3*numParticles)+2) = D_sliced(:,:,7);
D((1:3:3*numParticles)+1,1:3:3*numParticles) = D_sliced(:,:,2);
D((1:3:3*numParticles)+1,(1:3:3*numParticles)+1) = D_sliced(:,:,5);
D((1:3:3*numParticles)+1,(1:3:3*numParticles)+2) = D_sliced(:,:,8);
D((1:3:3*numParticles)+2,1:3:3*numParticles) = D_sliced(:,:,3);
D((1:3:3*numParticles)+2,(1:3:3*numParticles)+1) = D_sliced(:,:,6);
D((1:3:3*numParticles)+2,(1:3:3*numParticles)+2) = D_sliced(:,:,9);

R(1:3:3*numParticles,1:3:3*numParticles) = R_sliced(:,:,1);
R(1:3:3*numParticles,(1:3:3*numParticles)+1) = R_sliced(:,:,4);
R(1:3:3*numParticles,(1:3:3*numParticles)+2) = R_sliced(:,:,7);
R((1:3:3*numParticles)+1,1:3:3*numParticles) = R_sliced(:,:,2);
R((1:3:3*numParticles)+1,(1:3:3*numParticles)+1) = R_sliced(:,:,5);
R((1:3:3*numParticles)+1,(1:3:3*numParticles)+2) = R_sliced(:,:,8);
R((1:3:3*numParticles)+2,1:3:3*numParticles) = R_sliced(:,:,3);
R((1:3:3*numParticles)+2,(1:3:3*numParticles)+1) = R_sliced(:,:,6);
R((1:3:3*numParticles)+2,(1:3:3*numParticles)+2) = R_sliced(:,:,9);

idx_1 = sub2ind(size(Dia), 1:3:3*numParticles, 1:3:3*numParticles);
idx_2 = sub2ind(size(Dia), 1:3:3*numParticles, (1:3:3*numParticles)+1);
idx_3 = sub2ind(size(Dia), 1:3:3*numParticles, (1:3:3*numParticles)+2);
idx_4 = sub2ind(size(Dia), (1:3:3*numParticles)+1, 1:3:3*numParticles);
idx_5 = sub2ind(size(Dia), (1:3:3*numParticles)+1, (1:3:3*numParticles)+1);
idx_6 = sub2ind(size(Dia), (1:3:3*numParticles)+1, (1:3:3*numParticles)+2);
idx_7 = sub2ind(size(Dia), (1:3:3*numParticles)+2, 1:3:3*numParticles);
idx_8 = sub2ind(size(Dia), (1:3:3*numParticles)+2, (1:3:3*numParticles)+1);
idx_9 = sub2ind(size(Dia), (1:3:3*numParticles)+2, (1:3:3*numParticles)+2);

Dia(idx_1) = Dia_sliced(:,1);
Dia(idx_2) = Dia_sliced(:,2);
Dia(idx_3) = Dia_sliced(:,3);
Dia(idx_4) = Dia_sliced(:,4);
Dia(idx_5) = Dia_sliced(:,5);
Dia(idx_6) = Dia_sliced(:,6);
Dia(idx_7) = Dia_sliced(:,7);
Dia(idx_8) = Dia_sliced(:,8);
Dia(idx_9) = Dia_sliced(:,9);
end
