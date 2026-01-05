%--------------------------------------------------------------------------
% RefGreenFunction
%
% Computes the reflected dyadic Green’s function for a planar interface
% between a background medium (eps_back) and a substrate (eps_sub).  
% The evaluation is performed in Cartesian coordinates using a k‑space
% Sommerfeld integral with user‑specified numerical integration settings.
%
% INPUTS:
%   r          - Observation point [x, y, z]
%   r0         - Source point [x0, y0, z0]
%   x, y, z    - (Legacy arguments; overwritten by r)
%   eps_back   - Background permittivity
%   lambda     - Free‑space wavelength
%   comp       - Struct containing computational parameters:
%                   comp.eps                 → substrate permittivity
%                   comp.ComputationalMethod → coordinate system selector
%                   comp.IntegralMethod      → integration scheme ('trapz')
%
% DESCRIPTION:
%   • Computes transverse wavevector grids (kx, ky) with resolution chosen
%     adaptively based on the source height z0 to ensure convergence of the
%     Sommerfeld integral.
%   • Evaluates kz in each medium and constructs Fresnel reflection
%     coefficients for s‑ and p‑polarized components.
%   • Assembles the reflected Green’s tensor Gref(3×3) and computes each
%     component via 2D numerical integration over kx–ky space.
%
% NOTES:
%   • The 'trapz' integration method is included for completeness but is
%     not recommended due to slow convergence and high sampling demands.
%   • Only Gref(1,1) and Gref(1,2) are computed in this code fragment.
%
% OUTPUT:
%   Gref       - 3×3 reflected Green’s tensor evaluated at (r, r0)
%
%--------------------------------------------------------------------------

function Gref = RefGreenFunction(r,r0,x,y,z,eps_back,lambda,comp)

eps_sub = comp.eps; 

x0 = r0(1);
y0 = r0(2);
z0 = r0(3);

k1 = 2*pi*sqrt(eps_back)/lambda;
k2 = 2*pi*sqrt(eps_sub)/lambda;


switch comp.ComputationalMethod
    case 'GreenFunction_CartesianCoord'
        switch comp.IntegralMethod
            case 'trapz' %%Don't use this integration method
                x = r(1);
                y = r(2);
                z = r(3);

                if (z0>0)&&(z0<20e-9)
                    kmax = 250*k1;
                    kx_linear = linspace(-kmax, kmax,3104);
                    ky_linear = linspace(-kmax, kmax,3106);
                elseif (z0>=20e-9)&&(z0<100e-9)
                    kmax = 80*k1;
                    kx_linear = linspace(-kmax, kmax,1204);
                    ky_linear = linspace(-kmax, kmax,1206);
                elseif (z0>=100e-9)&&(z0<250e-9)
                    kmax = 30*k1;
                    kx_linear = linspace(-kmax, kmax,804);
                    ky_linear = linspace(-kmax, kmax,806);
                elseif (z0>=250e-9)&&(z0<500e-9)
                    kmax = 10*k1;
                    kx_linear = linspace(-kmax, kmax,504);
                    ky_linear = linspace(-kmax, kmax,506);
                elseif (z0>=500e-9)&&(z0<1100e-9)
                    kmax = 5*k1;
                    kx_linear = linspace(-kmax, kmax,204);
                    ky_linear = linspace(-kmax, kmax,206);
                else 
                    kmax = 3*k1;
                    kx_linear = linspace(-kmax, kmax,104);
                    ky_linear = linspace(-kmax, kmax,106);
                end

                dkx = kx_linear(2) - kx_linear(1);
                dky = ky_linear(2) - ky_linear(1);

                [kx,ky] = meshgrid(kx_linear,ky_linear);

                kz1 = sqrt(k1^2 - kx.^2 - ky.^2);
                kz2 = sqrt(k2^2 - kx.^2 - ky.^2);

                rspol = (kz1 - kz2) ./ (kz1 + kz2); 
                rppol = (eps_sub*kz1 - eps_back*kz2) ./ (eps_sub*kz1 + eps_back*kz2);

                Gref = zeros(3);

                Gref(1,1) = 1i/(8*pi^2) * trapz(trapz( ...
                    (rspol./(kz1.*(kx.^2+ky.^2)).*(ky.*ky) - rppol./(k1^2*(kx.^2+ky.^2)).*(kx.*kx.*kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)+kz1*(z+z0))))*dky)*dkx;
                Gref(1,2) = 1i/(8*pi^2) * trapz(trapz( ...
                    (rspol./(kz1.*(kx.^2+ky.^2)).*(-kx.*ky) - rppol./(k1^2*(kx.^2+ky.^2)).*(kx.*ky.*kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)+kz1*(z+z0))))*dky)*dkx;
                Gref(1,3) = 1i/(8*pi^2) * trapz(trapz( ...
                    (rspol./(kz1.*(kx.^2+ky.^2)).*(0) - rppol./(k1^2*(kx.^2+ky.^2)).*(kx.*(kx.^2+ky.^2))) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)+kz1*(z+z0))))*dky)*dkx;
                Gref(2,1) = Gref(1,2);
                Gref(2,2) = 1i/(8*pi^2) * trapz(trapz( ...
                    (rspol./(kz1.*(kx.^2+ky.^2)).*(kx.^2) - rppol./(k1^2*(kx.^2+ky.^2)).*(ky.^2.*kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)+kz1*(z+z0))))*dky)*dkx;
                Gref(2,3) = 1i/(8*pi^2) * trapz(trapz( ...
                    (rspol./(kz1.*(kx.^2+ky.^2)).*(0) - rppol./(k1^2*(kx.^2+ky.^2)).*(ky.*(kx.^2+ky.^2))) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)+kz1*(z+z0))))*dky)*dkx;
                Gref(3,1) = -Gref(1,3);
                Gref(3,2) = -Gref(2,3);
                Gref(3,3) = 1i/(8*pi^2) * trapz(trapz( ...
                    (rspol./(kz1.*(kx.^2+ky.^2)).*(0) - rppol./(k1^2*(kx.^2+ky.^2)).*((-(kx.^2+ky.^2).^2)./kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)+kz1*(z+z0))))*dky)*dkx;

                case 'quad2d'
                %%This method divided the 2D interval to seven sub-space: {-kmax<kxvar<k2,-kmax<kyvar<kmax},{k2<kxvar<kmax,-kmax<kyvar<kmax},
                %%{-k1<kxvar<k1,-sqrt(k1^2-kxvar^2)<kyvar<sqrt(k1^2-kxvar^2)},{-k2<kxvar<k2,sqrt(k1^2-kxvar^2)<kyvar<sqrt(k2^2-kxvar^2)},
                %%{-k2<kxvar<k2,-sqrt(k2^2-kxvar^2)<kyvar<-sqrt(k1^2-kxvar^2)},{-k2<kxvar<k2,-kmax<kyvar<-sqrt(k2^2-kxvar^2)},
                %%{-k2<kxvar<k2,sqrt(k2^2-kxvar^2)<kyvar<kmax}. The following code follows the order of these seven sub-spaces.
                    kmax = 125*k1; %% Need to be changed for different substrate materials
    
                    Gref_1 = zeros(3);
                    Gref_2 = zeros(3);
                    Gref_3 = zeros(3);
                    Gref_4 = zeros(3);
                    Gref_5 = zeros(3);
                    Gref_6 = zeros(3);
                    Gref_7 = zeros(3);
    
                    Gref_1(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_2(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_3(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_4(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_5(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_6(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_7(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr11'), ...
                        -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
               
                    Gref_1(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_2(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_3(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_4(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_5(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_6(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_7(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr12'), ...
                        -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2); 
    
                    Gref_1(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_2(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_3(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_4(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_5(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_6(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_7(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr13'), ...
                        -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2); 
    
                    Gref_1(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_2(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_3(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_4(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_5(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_6(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_7(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr22'), ...
                        -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
    
                    Gref_1(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_2(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_3(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_4(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_5(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_6(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_7(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr23'), ...
                        -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2); 
    
                    Gref_1(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_2(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_3(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_4(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_5(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_6(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    Gref_7(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gr33'), ...
                        -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                    
                    Gref = Gref_1 + Gref_2 + Gref_3 + Gref_4 + Gref_5 + Gref_6 + Gref_7;
                    Gref(2,1) = Gref(1,2);
                    Gref(3,1) = Gref(1,3);
                    Gref(3,2) = Gref(2,3);
                otherwise
                    error('Unknown integral method for computing transmitted field');
        end
        
        case 'GreenFunction_CylindricalCoord'
            kmax = 4000*k1;
            kmax_n = 6000;
            abstol = 1e-7;
            reltol = 1e-7;
            aa = 1e3;
            switch comp.GFWithSub_CylindricalCoord_interptype
                case 'Point'
                x = r(1);
                y = r(2);
                z = r(3);

                rho = sqrt((x-x0).^2 + (y-y0).^2);

                phi = atan2(y-y0,x-x0);
                Gref = zeros(3,3);     
                
                if (rho <1e-11)     
                    Gref_temp_1(1)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun1rho_0'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_1(3)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun3rho_0'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_1(4)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun1phi_0'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gref_temp_1(2)  = Gref_temp_1(1);
                    Gref_temp_1(5)  = Gref_temp_1(4);
                    Gref_temp_1(6)  = 0;
                    Gref_temp_1(7)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,[],z,z0,'fun1z_0'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_1(8)  = Gref_temp_1(7);
                    Gref_temp_1(9)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,[],z,z0,'fun3z_0'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);              

                    Gref_temp_2(1)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun1rho_0'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_2(3)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun3rho_0'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_2(4)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun1phi_0'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gref_temp_2(2)  = Gref_temp_2(1);
                    Gref_temp_2(5)  = Gref_temp_2(4);
                    Gref_temp_2(6)  = 0;
                    Gref_temp_2(7)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,[],z,z0,'fun1z_0'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_2(8)  = Gref_temp_2(7);
                    Gref_temp_2(9)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,[],z,z0,'fun3z_0'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);              

                    Gref_temp_3(1)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun1rho_0'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_3(3)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun3rho_0'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_3(4)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,[],z,z0,'fun1phi_0'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_3(2)  = Gref_temp_3(1);                
                    Gref_temp_3(5)  = Gref_temp_3(4);
                    Gref_temp_3(6)  = 0;
                    Gref_temp_3(7)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,[],z,z0,'fun1z_0'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_3(8)  = Gref_temp_3(7);
                    Gref_temp_3(9)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,[],z,z0,'fun3z_0'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);  
                                                  
                                                  
                    Gref_temp = Gref_temp_1 + Gref_temp_2 + Gref_temp_3; 
               
                
                    Gref(1,1)  = 1/(4*pi*k1^2)*Gref_temp(1);
                    Gref(1,2)  = 1/(4*pi*k1^2)*0;
                    Gref(1,3)  = 1/(4*pi*k1^2)*Gref_temp(3);
                    Gref(2,1)  = 1/(4*pi*k1^2)*0;
                    Gref(2,2)  = -1/(4*pi*k1^2)*Gref_temp(5);
                    Gref(2,3)  = 1/(4*pi*k1^2)*0;
                    Gref(3,1)  = 1/(4*pi*k1^2)*Gref_temp(7);
                    Gref(3,2)  = 1/(4*pi*k1^2)*0;
                    Gref(3,3)  = 1/(4*pi*k1^2)*Gref_temp(9);
                else
                    Gref_temp_1(1)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun1rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_1(3)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun3rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_1(4)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun1phi'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gref_temp_1(2)  = Gref_temp_1(1);
                    Gref_temp_1(5)  = Gref_temp_1(4);
                    Gref_temp_1(6)  = 0;
                    Gref_temp_1(7)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho,z,z0,'fun1z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_1(8)  = Gref_temp_1(7);
                    Gref_temp_1(9)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho,z,z0,'fun3z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);              

                    Gref_temp_2(1)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun1rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_2(2)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun3rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_2(4)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun1phi'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gref_temp_2(2)  = Gref_temp_2(1);
                    Gref_temp_2(5)  = Gref_temp_2(4);
                    Gref_temp_2(6)  = 0;
                    Gref_temp_2(7)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho,z,z0,'fun1z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_2(8)  = Gref_temp_2(7);
                    Gref_temp_2(9)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho,z,z0,'fun3z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);              

                    Gref_temp_3(1)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun1rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',aa*reltol,'AbsTol',abstol);
                    Gref_temp_3(3)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun3rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_3(4)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho,z,z0,'fun1phi'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_3(2)  = Gref_temp_3(1);                
                    Gref_temp_3(5)  = Gref_temp_3(4);
                    Gref_temp_3(6)  = 0;
                    Gref_temp_3(7)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho,z,z0,'fun1z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_3(8)  = Gref_temp_3(7);
                    Gref_temp_3(9)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho,z,z0,'fun3z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',aa*reltol,'AbsTol',abstol);              

                    Gref_temp = Gref_temp_1 + Gref_temp_2 + Gref_temp_3;

                    Gref_rot(1,1) =  cos(phi)*Gref_temp(1);
                    Gref_rot(1,2) =  sin(phi)*Gref_temp(2);
                    Gref_rot(1,3) =  Gref_temp(3);
                    Gref_rot(2,1) =  sin(phi)*Gref_temp(4);
                    Gref_rot(2,2) =  -cos(phi)*Gref_temp(5);
                    Gref_rot(2,3) =  Gref_temp(6);
                    Gref_rot(3,1) =  cos(phi)*Gref_temp(7);
                    Gref_rot(3,2) =  sin(phi)*Gref_temp(8);
                    Gref_rot(3,3) =  Gref_temp(9);

                    Gref = [cos(phi),-sin(phi),0; sin(phi),cos(phi),0; 0, 0, 1]*Gref_rot/(4*pi*k1^2);

                end

            case 'ZPlane'
                Gref = zeros(length(y),length(x),3,3);
                rhomax = max([sqrt((x(end)-x0)^2+(y(end)-y0)^2),sqrt((x(1)-x0)^2+(y(end)-y0)^2),...
                                  sqrt((x(end)-x0)^2+(y(1)-y0)^2),sqrt((x(1)-x0)^2+(y(1)-y0)^2)]);
                rho = linspace(0,rhomax,101);
                rho = rho(2:end);

                Gref_temp_1 = zeros(9,length(rho));
                Gref_temp_2 = zeros(9,length(rho));
                Gref_temp_3 = zeros(9,length(rho));
                
                for i = 1:length(rho)
                    Gref_temp_1(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun1rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_1(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun3rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_1(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun1phi'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gref_temp_1(2,i)  = Gref_temp_1(1);
                    Gref_temp_1(5,i)  = Gref_temp_1(4);
                    Gref_temp_1(6,i)  = 0;
                    Gref_temp_1(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun1z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_1(8,i)  = Gref_temp_1(7);
                    Gref_temp_1(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun3z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);              

                    Gref_temp_2(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun1rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_2(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun3rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_2(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun1phi'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gref_temp_2(2,i)  = Gref_temp_2(1);
                    Gref_temp_2(5,i)  = Gref_temp_2(4);
                    Gref_temp_2(6,i)  = 0;
                    Gref_temp_2(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun1z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_2(8,i)  = Gref_temp_2(7);
                    Gref_temp_2(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun3z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);              

                    Gref_temp_3(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun1rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_3(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun3rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_3(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun1phi'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gref_temp_3(2,i)  = Gref_temp_3(1);                
                    Gref_temp_3(5,i)  = Gref_temp_3(4);
                    Gref_temp_3(6,i)  = 0;
                    Gref_temp_3(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun1z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                                     
                    Gref_temp_3(8,i)  = Gref_temp_3(7);
                    Gref_temp_3(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun3z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);  
                end
                
                Gref_temp = Gref_temp_1 + Gref_temp_2 + Gref_temp_3;

                Gref_temp1_0  = interp1(rho,Gref_temp(1,:),0,'spline','extrap');
                Gref_temp2_0  = Gref_temp1_0;
                Gref_temp3_0  = interp1(rho,Gref_temp(3,:),0,'spline','extrap');
                Gref_temp4_0  = interp1(rho,Gref_temp(4,:),0,'spline','extrap');
                Gref_temp5_0  = Gref_temp4_0;
                Gref_temp6_0  = 0;
                Gref_temp7_0  = interp1(rho,Gref_temp(7,:),0,'spline','extrap');
                Gref_temp8_0  = Gref_temp7_0;
                Gref_temp9_0  = interp1(rho,Gref_temp(9,:),0,'spline','extrap');
                
                rho = [0,rho];

                Gref_temp_new(1,:)  =  [Gref_temp1_0,Gref_temp(1,:)];
                Gref_temp_new(2,:)  =  [Gref_temp2_0,Gref_temp(2,:)];
                Gref_temp_new(3,:)  =  [Gref_temp3_0,Gref_temp(3,:)];
                Gref_temp_new(4,:)  =  [Gref_temp4_0,Gref_temp(4,:)];
                Gref_temp_new(5,:)  =  [Gref_temp5_0,Gref_temp(5,:)];
                Gref_temp_new(6,:)  =  [Gref_temp6_0,Gref_temp(6,:)];
                Gref_temp_new(7,:)  =  [Gref_temp7_0,Gref_temp(7,:)];
                Gref_temp_new(8,:)  =  [Gref_temp8_0,Gref_temp(8,:)];
                Gref_temp_new(9,:)  =  [Gref_temp9_0,Gref_temp(9,:)];
                
                phi = linspace(-pi,pi,101);
                [RHO,PHI]=meshgrid(rho,phi);

                Gref_temp1_2D_Cy = repmat(Gref_temp_new(1,:), length(phi), 1);
                Gref_temp2_2D_Cy = repmat(Gref_temp_new(2,:), length(phi), 1);
                Gref_temp3_2D_Cy = repmat(Gref_temp_new(3,:), length(phi), 1);
                Gref_temp4_2D_Cy = repmat(Gref_temp_new(4,:), length(phi), 1);
                Gref_temp5_2D_Cy = repmat(Gref_temp_new(5,:), length(phi), 1);
                Gref_temp6_2D_Cy = repmat(Gref_temp_new(6,:), length(phi), 1);
                Gref_temp7_2D_Cy = repmat(Gref_temp_new(7,:), length(phi), 1);
                Gref_temp8_2D_Cy = repmat(Gref_temp_new(8,:), length(phi), 1);
                Gref_temp9_2D_Cy = repmat(Gref_temp_new(9,:), length(phi), 1);

                COSPHI = repmat(cos(phi.'),1,length(rho));
                SINPHI =  repmat(sin(phi.'),1,length(rho));

                COSPHI90 = repmat(cos(phi.'-pi/2),1,length(rho));
                SINPHI90 =  repmat(sin(phi.'-pi/2),1,length(rho));
                
                
                Gref_temp1_2D_Cy2Ca = COSPHI.*COSPHI.*Gref_temp1_2D_Cy - SINPHI.*SINPHI.*Gref_temp4_2D_Cy;
                Gref_temp2_2D_Cy2Ca = COSPHI.*COSPHI90.*Gref_temp2_2D_Cy - SINPHI.*SINPHI90.*Gref_temp5_2D_Cy;
                Gref_temp3_2D_Cy2Ca = COSPHI.*Gref_temp3_2D_Cy;
                Gref_temp4_2D_Cy2Ca = SINPHI.*COSPHI.*Gref_temp1_2D_Cy + COSPHI.*SINPHI.*Gref_temp4_2D_Cy;
                Gref_temp5_2D_Cy2Ca = SINPHI.*COSPHI90.*Gref_temp2_2D_Cy + COSPHI.*SINPHI90.*Gref_temp5_2D_Cy;
                Gref_temp6_2D_Cy2Ca = SINPHI.*Gref_temp3_2D_Cy;
                Gref_temp7_2D_Cy2Ca = COSPHI.*Gref_temp7_2D_Cy;
                Gref_temp8_2D_Cy2Ca = COSPHI90.*Gref_temp8_2D_Cy;
                Gref_temp9_2D_Cy2Ca = Gref_temp9_2D_Cy;
                
                [XM,YM] = meshgrid(x,y);
                
                Gref_temp1_2D_Ca = interp2(RHO,PHI,real(Gref_temp1_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp1_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gref_temp2_2D_Ca = interp2(RHO,PHI,real(Gref_temp2_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp2_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gref_temp3_2D_Ca = interp2(RHO,PHI,real(Gref_temp3_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp3_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gref_temp4_2D_Ca = interp2(RHO,PHI,real(Gref_temp4_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp4_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gref_temp5_2D_Ca = interp2(RHO,PHI,real(Gref_temp5_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp5_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
                Gref_temp6_2D_Ca = interp2(RHO,PHI,real(Gref_temp6_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp6_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)); 
                       
                Gref_temp7_2D_Ca = interp2(RHO,PHI,real(Gref_temp7_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag( Gref_temp7_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
                Gref_temp8_2D_Ca = interp2(RHO,PHI,real(Gref_temp8_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gref_temp8_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
                Gref_temp9_2D_Ca = interp2(RHO,PHI,real(Gref_temp9_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag( Gref_temp9_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

               Gref(:,:,1,1) = 1/(4*pi*k1^2)*Gref_temp1_2D_Ca;
               Gref(:,:,1,2) = 1/(4*pi*k1^2)*Gref_temp2_2D_Ca;
               Gref(:,:,1,3) = 1/(4*pi*k1^2)*Gref_temp3_2D_Ca;
               Gref(:,:,2,1) = 1/(4*pi*k1^2)*Gref_temp4_2D_Ca;
               Gref(:,:,2,2) = 1/(4*pi*k1^2)*Gref_temp5_2D_Ca;
               Gref(:,:,2,3) = 1/(4*pi*k1^2)*Gref_temp6_2D_Ca;
               Gref(:,:,3,1) = 1/(4*pi*k1^2)*Gref_temp7_2D_Ca;
               Gref(:,:,3,2) = 1/(4*pi*k1^2)*Gref_temp8_2D_Ca;
               Gref(:,:,3,3) = 1/(4*pi*k1^2)*Gref_temp9_2D_Ca;
        end
end
end
