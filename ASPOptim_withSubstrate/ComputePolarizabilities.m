%--------------------------------------------------------------------------
% ComputePolarizabilities
%
% Computes the electric dipole polarizabilities for a collection of
% particles with specified materials, sizes, and illumination conditions.
% Supports multiple polarizability models (CM, RR, DGF, LDR, FCD) and both
% pure and core–shell material types. Material permittivities are retrieved
% from an external library (material_parameters.mat).
%
% INPUTS:
%   materials  - Cell array of material names (strings)
%   diameters  - Cell array of particle size parameters:
%                   {d} for single‑material particles
%                   {d_core, d_shell} for core–shell particles
%   lambda     - Illumination wavelength
%   eps_back   - Background permittivity
%   Einc       - Struct describing the incident field (used for LDR model):
%                   type, polarization, theta, phi, lambda
%   PolarizabilityType - Struct specifying:
%                   model  → 'CM','RR','DGF','LDR','FCD'
%                   volumn → 'sphere' or 'cube'
%
% DESCRIPTION:
%   • Loads a material library containing wavelength‑dependent permittivity
%     data for each material.
%   • For each particle:
%         – Locates the corresponding material entry.
%         – Interpolates complex permittivity at the target wavelength.
%         – Computes the Clausius–Mossotti (CM) polarizability.
%         – Applies model‑specific corrections:
%               CM  → basic electrostatic polarizability
%               RR  → radiative‑reaction correction
%               DGF → dynamic Green‑function correction
%               LDR → lattice‑dispersion‑relation correction (requires
%                      incident field direction and polarization)
%               FCD → filtered‑coupled‑dipole correction
%         – For core–shell particles, computes effective permittivities
%           using analytic mixing formulas before applying CM/RR correction.
%
% OUTPUT:
%   alphas  - 1×N array of complex dipole polarizabilities
%
% NOTES:
%   • All models assume non‑magnetic media (μ = 1).
%   • Volume formulas for spheres and cubes do not include skin‑depth
%     corrections unless explicitly added.
%   • LDR model requires a plane‑wave source; an error is thrown otherwise.
%   • Material lookup is strict; unmatched names trigger an error.
%
%--------------------------------------------------------------------------
function alphas = ComputePolarizabilities(materials,diameters,lambda,eps_back,Einc,PolarizabilityType)
eps0 = 8.854187e-12;%C^2 N^-1 m^-2
numParticles = length(materials);

%Load material library:
load('material_parameters.mat');
numMats = length(mats);

alphas = zeros(1,numParticles);
for p=1:numParticles
    %Search material library:
    stillSearching = true;
    m=1;
    while stillSearching
        if m>numMats
            error('Material not found in library.');
        elseif strcmp(materials(p),mats(m).name)
            stillSearching = false;
        else
            m=m+1;
        end
    end
    
    if strcmp(mats(m).type, 'pure')            
        eps = interp1(mats(m).wlrange, mats(m).ep, lambda,'linear','extrap') + ...
            1i*interp1(mats(m).wlrange, mats(m).epp, lambda,'linear','extrap');
        n = sqrt(eps);
        switch PolarizabilityType.model
            case 'CM'
            switch PolarizabilityType.volumn
                case 'sphere'
                vol = 4*pi*(diameters{p}(1)/2)^3/3;
                case 'cube'
                vol = diameters{p}(1)^3; %without skin depth correction
            end
                alphas(p) = 3*vol*eps0*(eps-eps_back)/(eps+2*eps_back);
            case 'RR'
                switch PolarizabilityType.volumn
                case 'sphere'
                vol = 4*pi*(diameters{p}(1)/2)^3/3;
                case 'cube'
                vol = diameters{p}(1)^3; %without skin depth correction
                end
                alphacm = 3*vol*eps0*(eps-eps_back)/(eps+2*eps_back);
                alphas(p) = alphacm/(1 - 1i*(2*pi/lambda)^3/(6*pi*eps0)*alphacm);
            case 'DGF'
                switch PolarizabilityType.volumn
                case 'sphere'
                vol = 4*pi*(diameters{p}(1)/2)^3/3;
                case 'cube'
                vol = diameters{p}(1)^3; %without skin depth correction
                end
                d = diameters{p}(1);
                k = (2*pi/lambda)*sqrt(eps_back);
                alphacm = 3*vol*eps0*(eps-eps_back)/(eps+2*eps_back);
                t1 = 1/(4*pi*eps0)*(1.611992*(k*d)^2 + (2/3)*1i*(k*d)^3);
                alphas(p) = alphacm/(1-(alphacm/d^3)*t1);
             case 'LDR'
                if strcmp(Einc.type,'PlaneWave')
                    switch Einc.polarization
                    case 's'
                        polvec = [-sin(Einc.phi),cos(Einc.phi),0]; %To have the same sign with FDTD
                    case 'p'
                        polvec = [-cos(Einc.phi)*cos(Einc.theta),...
                            -sin(Einc.phi)*cos(Einc.theta),sin(Einc.theta)];
                    end
                    avec = [sin(Einc.theta)*cos(Einc.phi), sin(Einc.theta)*sin(Einc.phi), ...
                        cos(Einc.theta)];
                else
                    error('Wrong source type when computing LDR type polarizabilities!\n');
                end  
                switch PolarizabilityType.volumn
                case 'sphere'
                vol = 4*pi*(diameters{p}(1)/2)^3/3;
                case 'cube'
                vol = diameters{p}(1)^3; %without skin depth correction
                end
                S = sum((polvec.*avec).^2);
                d = diameters{p}(1);
                k = (2*pi/Einc.lambda) * sqrt(eps_back);
                alphacm = 3*vol*eps0*(eps-eps_back)/(eps+2*eps_back);
                t1 = (1/(4*pi*eps0))*(1.8915316-0.1648469*(eps/eps_back)+1.7700004*(eps/eps_back)*S*(k*d)^2 + (2/3)*1i*(k*d)^3);
                alphas(p) = alphacm/(1-(alphacm/d^3)*t1);
                case 'FCD'
                d = diameters{p}(1);
                vol = d^3; %without skin depth correction
                k = 2*pi/Einc.lambda * sqrt(eps_back);
                alphacm = 3*vol*eps0*(eps-eps_back)/(eps+2*eps_back);
                t1 = 4*pi*eps0*(4/3*(k*d)^2+2/3*(k*d)^3*(1i+1/pi*(log((pi-k*d)/(pi+k*d)))));
                alphas(p) = alphacm/(1-(alphacm/d^3)*t1);
        end
    elseif strcmp(mats(m).type, 'shell')
        r1 = diameters{p}(1)/2;
        r2 = diameters{p}(2)/2;
        P = 1 - (r1/r2)^3;
        eps1 = interp1(mats(m).wlrange1, mats(m).ep1, lambda) + ...
            1i*interp1(mats(m).wlrange1, mats(m).epp1, lambda);
        eps2 = interp1(mats(m).wlrange2, mats(m).ep2, lambda) + ...
            1i*interp1(mats(m).wlrange2, mats(m).epp2, lambda);
        epsa = eps1*(3-2*P) + 2*eps2*P;
        epsb = eps1*P + eps13*(3-P);
        
        alphacm = 4*pi*eps0*r2^3 * ((eps2*epsa-eps_back*epsb)/...
            (eps2*epsa+2*eps_back*epsb));
        alphas(p) = alphacm / (1 - 1i*(2*pi/lambda)^3/(6*pi*eps0)*alphacm);
   end
end
