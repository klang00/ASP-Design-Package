%--------------------------------------------------------------------------
% AJ_SolveDDA
%
% Solves the discrete-dipole approximation (DDA) linear system for the
% induced dipole moments p⃗ at all particle locations. This routine forms
% the full interaction matrix A from the Green-function matrices (D, R, Dia)
% and the particle polarizabilities α, then solves:
%
%       A p = b
%
% where b encodes the incident electric field at each dipole.
%
% INPUTS:
%   D        - 3N×3N free‑space interaction matrix
%   R        - 3N×3N reflected‑field interaction matrix
%   Dia      - 3N×3N diagonal self‑interaction matrix
%   alphas   - 1×N array of particle polarizabilities
%   Einc     - N×3 array of incident electric fields at dipole centers
%   lambda   - Free‑space wavelength
%   eps_back - Background permittivity
%
% DESCRIPTION:
%   • Computes ω² μ₀ μ ε_back, which appears in the DDA formulation of the
%     self‑term and the right‑hand side vector b.
%
%   • Reshapes the incident field Einc into a 3N×1 vector and forms:
%         b = −Einc / (ω² μ ε)
%
%   • Constructs the Green‑function matrices:
%         DRMatrix = D + R
%         ZMatrix  = D + R + Dia
%     (Note: ZMatrix and DRMatrix contain only Green‑function terms; α is
%      applied afterward, which differs from some formulations in the paper.)
%
%   • Builds the full system matrix A by multiplying each 3×3 block column
%     of ZMatrix by the corresponding particle polarizability α_k.
%
%   • Solves the linear system A x = b for the auxiliary vector x.
%
%   • Converts x into physical dipole moments using:
%         p_k = α_k ε_back x_k
%
% OUTPUTS:
%   pvecs     - N×3 array of induced dipole moments
%   ZMatrix   - 3N×3N Green‑function matrix including diagonal terms
%   DRMatrix  - 3N×3N free‑space + reflected interaction matrix
%
% NOTES:
%   • Time‑harmonic convention exp(+iωt) is assumed.
%   • The formulation separates α from the Green‑function matrices to allow
%     model‑dependent polarizabilities without recomputing G.
%   • The system is solved directly via backslash; iterative solvers may be
%     substituted for large N.
%
%--------------------------------------------------------------------------
function [pvecs,ZMatrix,DRMatrix] = AJ_SolveDDA(D,R,Dia,alphas,Einc,lambda,eps_back)
%Zmatrix and DRMatrix don't contain alphas, just G term, and this is
%different from the paper
%Constant
c = 2.99792458e8; %m/s
omsqmu = (2*pi*c/lambda)^2*4*pi*1e-7*1*eps_back; %omega^2 * mu0 * mu

numParticles = length(alphas);
A = zeros(3*numParticles,3*numParticles);

%Reshape Einc values at dipoles into a single column vector
Einc_T = Einc.';
Einc_lin = Einc_T(:);
b = -Einc_lin/omsqmu; %b vector in Ax=b problem

%Compute Zmatrix and DRmatrix
DRMatrix = D+R;
ZMatrix = D+R+Dia;

%Compute matrix inverse
for k = 1:numParticles
    A(:,(3*k-2):3*k) = ZMatrix(:,(3*k-2):3*k)*alphas(k);
end
x = A\b;
pvecs_lin = zeros(3*numParticles,1);


%Compute dipole moments based on electric fields at each dipole
for k = 1:numParticles
    pvecs_lin((k-1)*3+1:k*3) = x((k-1)*3+1:k*3)*alphas(k)*eps_back;
end

pvecs_T = reshape(pvecs_lin,[3,numParticles]);
pvecs = pvecs_T.';  
end
