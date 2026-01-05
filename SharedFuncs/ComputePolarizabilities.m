% COMPUTEPOLARIZABILITIES  Compute corrected dipole polarizabilities for particles.
%
%   alphas = ComputePolarizabilities(materials, diameters, lambda, eps_back)
%
%   Computes the complex electric dipole polarizability for a set of
%   spherical particles, using either a homogeneous ("pure") material model
%   or a core–shell ("shell") model. Material permittivities are retrieved
%   from a loaded material library and interpolated at the specified
%   wavelength. The returned polarizabilities include the standard
%   radiative‑reaction correction.
%
%   INPUTS:
%       materials   - 1×N cell array of material names. Each name must match
%                     an entry in material_parameters.mat.
%
%       diameters   - 1×N cell array of diameter specifications:
%                         • For 'pure' materials: {d}
%                         • For 'shell' materials: {d_core, d_shell}
%
%       lambda      - Wavelength at which to evaluate permittivities.
%
%       eps_back    - Background permittivity (host medium).
%
%   OUTPUT:
%       alphas      - 1×N array of complex dipole polarizabilities.
%
%   MATERIAL LIBRARY FORMAT (material_parameters.mat):
%       mats(m).name       Material name (string)
%       mats(m).type       'pure' or 'shell'
%
%       For 'pure' materials:
%           mats(m).wlrange   Wavelength sampling points
%           mats(m).ep        Real part of permittivity
%           mats(m).epp       Imaginary part of permittivity
%
%       For 'shell' materials:
%           mats(m).wlrange1, mats(m).ep1, mats(m).epp1   (core)
%           mats(m).wlrange2, mats(m).ep2, mats(m).epp2   (shell)
%
%   DESCRIPTION:
%       • Pure materials:
%           Uses the Clausius–Mossotti (Lorentz–Lorenz) expression:
%               α_CM = 3Vε0 (ε − ε_b) / (ε + 2ε_b)
%           where V is the particle volume and ε_b is the background
%           permittivity.
%
%       • Core–shell particles:
%           Uses the standard analytical polarizability for concentric
%           spheres, expressed in terms of effective parameters epsa and epsb.
%
%       • Radiative correction:
%           The final polarizability includes the dipole radiation reaction
%           term:
%               α = α_CM / (1 − i k^3 α_CM / (6π ε0))
%           where k = 2π / λ.
%
%   NOTES:
%       • Material names must match exactly; otherwise an error is thrown.
%       • Interpolation is linear in wavelength; extrapolation is allowed for
%         pure materials.
%       • All quantities are returned as complex phasors.
%
%   This function is part of the material‑response utilities for
%   dipole‑based scattering simulations.
function alphas = ComputePolarizabilities(materials,diameters,lambda,eps_back)
eps0 = 8.85e-12; %C^2 N^-1 m^-2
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

        vol = 4/3*pi*(diameters{p}(1)/2)^3; %without skin depth correction
        alphacm = 3*vol*eps0*(eps-eps_back)/(eps+2*eps_back);
        
    elseif strcmp(mats(m).type, 'shell')
        r1 = diameters{p}(1)/2;
        r2 = diameters{p}(2)/2;
        P = 1 - (r1/r2)^3;
        eps1 = interp1(mats(m).wlrange1, mats(m).ep1, lambda) + ...
            1i*interp1(mats(m).wlrange1, mats(m).epp1, lambda);
        eps2 = interp1(mats(m).wlrange2, mats(m).ep2, lambda) + ...
            1i*interp1(mats(m).wlrange2, mats(m).epp2, lambda);
        epsa = eps1*(3-2*P) + 2*eps2*P;
        epsb = eps1*P + eps2*(3-P);
        
        alphacm = 4*pi*eps0*r2^3 * ((eps2*epsa-eps_back*epsb)/...
            (eps2*epsa+2*eps_back*epsb));
    end
    
    alphas(p) = alphacm / (1 - 1i*(2*pi/lambda)^3/(6*pi*eps0)*alphacm);
end