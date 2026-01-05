%--------------------------------------------------------------------------
% TraGreenFunction
%
% Computes the transmitted dyadic Green’s function for a planar interface
% between a background medium (eps_back) and a substrate (eps_sub).  
% The evaluation is performed in Cartesian coordinates using a k‑space
% Sommerfeld integral with user‑specified numerical integration settings.
%
% INPUTS:
%   r          - Observation point [x, y, z] in the substrate region
%   r0         - Source point [x0, y0, z0] in the background region
%   x, y, z    - (Legacy arguments; overwritten by r)
%   eps_back   - Background permittivity
%   lambda     - Free‑space wavelength
%   comp       - Struct containing computational parameters:
%                   comp.eps                 → substrate permittivity
%                   comp.ComputationalMethod → coordinate system selector
%                   comp.IntegralMethod      → integration scheme ('trapz','quad2d')
%
% DESCRIPTION:
%   • Constructs transverse wavevector grids (kx, ky) with adaptive
%     resolution based on the source height z0 to ensure convergence of the
%     Sommerfeld integral for transmitted fields.
%   • Computes kz in each medium and evaluates Fresnel transmission
%     coefficients for s‑ and p‑polarized components.
%   • Assembles the transmitted Green’s tensor Gtra(3×3) and evaluates each
%     component via:
%         – 2D numerical integration using trapz (not recommended), or
%         – Region‑partitioned integration using quad2d over seven
%           sub‑domains that isolate propagating and evanescent sectors.
%
% NOTES:
%   • The 'trapz' method is included for completeness but converges slowly
%     and requires extremely dense sampling in k‑space.
%   • The 'quad2d' method partitions the integration domain to handle
%     branch cuts and evanescent regions more robustly.
%   • Only the first several tensor components are shown in this code
%     fragment; the full implementation continues analogously.
%
% OUTPUT:
%   Gtra       - 3×3 transmitted Green’s tensor evaluated at (r, r0)
%
%--------------------------------------------------------------------------
function Gtra = TraGreenFunction(r,r0,x,y,z,eps_back,lambda,comp)

eps_sub = comp.eps; 

x0 = r0(1);
y0 = r0(2);
z0 = r0(3);

k1 = 2*pi*sqrt(eps_back)/lambda;
k2 = 2*pi*sqrt(eps_sub)/lambda;


switch comp.ComputationalMethod
    case 'GreenFunction_CartesianCoord'
        switch comp.IntegralMethod
            case 'trapz'   %%Don't use this integration method    
                x = r(1);
                y = r(2);
                z = r(3);
                
                if (z0>0)&&(z0<10e-9)
                    kmax = 250*k1;
                    kx_linear = linspace(-kmax, kmax,3104);
                    ky_linear = linspace(-kmax, kmax,3106);
                elseif (z0>=10e-9)&&(z0<50e-9)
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
                elseif (z0>=500e-9)&&(z0<1000e-9)
                    kmax = 5*k1;
                    kx_linear = linspace(-kmax, kmax,204);
                    ky_linear = linspace(-kmax, kmax,206);
                else 
                    kmax = 2*k1;
                    kx_linear = linspace(-kmax, kmax,104);
                    ky_linear = linspace(-kmax, kmax,106);
                end

                dkx = kx_linear(2) - kx_linear(1);
                dky = ky_linear(2) - ky_linear(1);

                [kx,ky] = meshgrid(kx_linear,ky_linear);

                kz1 = sqrt(k1^2 - kx.^2 - ky.^2);
                kz2 = sqrt(k2^2 - kx.^2 - ky.^2);

                tspol = 2*kz1 ./ (kz1 + kz2); 
                tppol = 2*eps_sub*kz1.*sqrt(eps_back/eps_sub) ./ (eps_sub*kz1 + eps_back*kz2);

                Gtra = zeros(3);

                Gtra(1,1) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(ky.*ky) + tppol./(k1*k2*(kx.^2+ky.^2)).*(kx.*kx.*kz2)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(1,2) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(-kx.*ky) + tppol./(k1*k2*(kx.^2+ky.^2)).*(kx.*ky.*kz2)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(1,3) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(0) + tppol./(k1*k2*(kx.^2+ky.^2)).*(kx.*kz2.*(kx.^2+ky.^2)./kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(2,1) = Gtra(1,2);
                Gtra(2,2) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(kx.^2) + tppol./(k1*k2*(kx.^2+ky.^2)).*(ky.^2.*kz2)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(2,3) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(0) + tppol./(k1*k2*(kx.^2+ky.^2)).*(ky.*kz2.*(kx.^2+ky.^2)./kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(3,1) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(0) + tppol./(k1*k2*(kx.^2+ky.^2)).*(kx.*(kx.^2+ky.^2))) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(3,2) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(0) + tppol./(k1*k2*(kx.^2+ky.^2)).*(ky.*(kx.^2+ky.^2))) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
                Gtra(3,3) = 1i/(8*pi^2) * trapz(trapz( ...
                    (tspol./(kz1.*(kx.^2+ky.^2)).*(0) + tppol./(k1^2*(kx.^2+ky.^2)).*(((kx.^2+ky.^2).^2)./kz1)) .* ...
                    exp(1i*(kx*(x-x0)+ky*(y-y0)-kz2*z+kz1*z0)))*dky)*dkx;
   
             case 'quad2d'
                %%This method divided the 2D interval to seven sub-space: {-kmax<kxvar<k2,-kmax<kyvar<kmax},{k2<kxvar<kmax,-kmax<kyvar<kmax},
                %%{-k1<kxvar<k1,-sqrt(k1^2-kxvar^2)<kyvar<sqrt(k1^2-kxvar^2)},{-k2<kxvar<k2,sqrt(k1^2-kxvar^2)<kyvar<sqrt(k2^2-kxvar^2)},
                %%{-k2<kxvar<k2,-sqrt(k2^2-kxvar^2)<kyvar<-sqrt(k1^2-kxvar^2)},{-k2<kxvar<k2,-kmax<kyvar<-sqrt(k2^2-kxvar^2)},
                %%{-k2<kxvar<k2,sqrt(k2^2-kxvar^2)<kyvar<kmax}. The following code follows the order of these seven sub-spaces.
                kmax = 250*k1; %% Need to be changed for different substrate materials
                Gtra_1 = zeros(3);
                Gtra_2 = zeros(3);
                Gtra_3 = zeros(3);
                Gtra_4 = zeros(3);
                Gtra_5 = zeros(3);
                Gtra_6 = zeros(3);
                Gtra_7 = zeros(3);

                Gtra_1(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(1,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt11'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
           
                Gtra_1(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(1,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt12'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2); 

                Gtra_1(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(1,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt13'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2); 

                Gtra_1(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(2,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt22'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);

                Gtra_1(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(2,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt23'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2); 

                Gtra_1(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(3,1) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt31'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);


                Gtra_1(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(3,2) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt32'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);

                Gtra_1(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    -kmax,-k2,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_2(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    k2,kmax,-kmax,kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_3(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    -k1,k1,@(kxvar)-sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_4(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    -k2,k2,@(kxvar)sqrt(k1^2-kxvar.^2),@(kxvar)sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_5(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    -k2,k2,@(kxvar)-sqrt(k2^2-kxvar.^2),@(kxvar)-sqrt(k1^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_6(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    -k2,k2,@(kxvar)sqrt(k2^2-kxvar.^2),kmax,'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                Gtra_7(3,3) = quad2d(@(kxvar,kyvar) GF_Cartesian_functionhandle(eps_back,eps_sub,lambda,kxvar,kyvar,r,r0,'Gt33'), ...
                    -k2,k2,-kmax,@(kxvar)-sqrt(k2^2-kxvar.^2),'MaxFunEvals',5e3,'RelTol',1e-3,'AbsTol',1e-2);
                
                Gtra = Gtra_1 + Gtra_2 + Gtra_3 + Gtra_4 + Gtra_5 + Gtra_6 + Gtra_7;
                Gtra(2,1) = Gtra(1,2);
            otherwise
                error('Unknown integral method for computing transmitted field');
        end
        
        case 'GreenFunction_CylindricalCoord'
          kmax = 4000*k1;
          kmax_n = 6000;
          abstol = 1e-5;
          reltol = 1e-7;
          switch comp.GFWithSub_CylindricalCoord_interptype
            case 'Point'
                x = r(1);
                y = r(2);
                z = r(3);

                rho_actual = sqrt((x-x0).^2 + (y-y0).^2);
                if (rho_actual <= 1e-15)
                    rho = linspace(0,1e-10,51);
                    rho = rho(2:end);
                else
                    rho = rho_actual;
                end
                phi = atan2(y-y0,x-x0);

                Gtra_temp_1 = zeros(9,length(rho));
                Gtra_temp_2 = zeros(9,length(rho));
                Gtra_temp_3 = zeros(9,length(rho));
                
                for i = 1:length(rho)
                    Gtra_temp_1(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_1(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun4rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);                               
                    Gtra_temp_1(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2phi'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_1(2,i)  = Gtra_temp_1(1,i);
                    Gtra_temp_1(5,i)  = Gtra_temp_1(4,i);
                    Gtra_temp_1(6,i)  = 0;
                    Gtra_temp_1(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun2z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_1(8,i)  = Gtra_temp_1(7,i);
                    Gtra_temp_1(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun4z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);                                          
                    Gtra_temp_2(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_2(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun4rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);                               
                    Gtra_temp_2(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2phi'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_2(2,i)  = Gtra_temp_2(1,i);
                    Gtra_temp_2(5,i)  = Gtra_temp_2(4,i);
                    Gtra_temp_2(6,i)  = 0;
                    Gtra_temp_2(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun2z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_2(8,i)  = Gtra_temp_2(7,i);
                    Gtra_temp_2(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun4z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);                                          
              
                    Gtra_temp_3(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_3(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun4rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);                               
                    Gtra_temp_3(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2phi'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    
                    Gtra_temp_3(2,i)  = Gtra_temp_3(1,i);
                    Gtra_temp_3(5,i)  = Gtra_temp_3(4,i);
                    Gtra_temp_3(6,i)  = 0;
                    Gtra_temp_3(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun2z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_3(8,i)  = Gtra_temp_3(7,i);
                    Gtra_temp_3(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun4z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);                                          
                end
                
                Gtra_temp = Gtra_temp_1 + Gtra_temp_2 + Gtra_temp_3; 
                
                
                if (rho_actual <= 1e-15)     
                    Gtra_interp(1,1)  = interp1(rho,Gtra_temp(1,:),0,'spline','extrap');
                    Gtra_interp(1,3)  = interp1(rho,Gtra_temp(3,:),0,'spline','extrap');
                    Gtra_interp(2,1)  = interp1(rho,Gtra_temp(4,:),0,'spline','extrap');
                    Gtra_interp(1,2)  = Gtra_interp(1,1);
                    Gtra_interp(2,2)  = Gtra_interp(2,1);
                    Gtra_interp(2,3)  = 0;
                    Gtra_interp(3,1)  = interp1(rho,Gtra_temp(7,:),0,'spline','extrap');
                    Gtra_interp(3,2)  = Gtra_interp(3,1);
                    Gtra_interp(3,3)  = interp1(rho,Gtra_temp(9,:),0,'spline','extrap');
                else
                    Gtra_interp(1,1)  = Gtra_temp(1,1);
                    Gtra_interp(1,2)  = Gtra_temp(2,1);
                    Gtra_interp(1,3)  = Gtra_temp(3,1);
                    Gtra_interp(2,1)  = Gtra_temp(4,1);
                    Gtra_interp(2,2)  = Gtra_temp(5,1);
                    Gtra_interp(2,3)  = Gtra_temp(6,1);
                    Gtra_interp(3,1)  = Gtra_temp(7,1);
                    Gtra_interp(3,2)  = Gtra_temp(8,1);
                    Gtra_interp(3,3)  = Gtra_temp(9,1);
                end
              
                Gtra_rot_1(1,1) =  cos(phi)*Gtra_interp(1,1);
                Gtra_rot_1(1,2) =  sin(phi)*Gtra_interp(1,2);
                Gtra_rot_1(1,3) =  Gtra_interp(1,3);
                Gtra_rot_1(2,1) =  sin(phi)*Gtra_interp(2,1);
                Gtra_rot_1(2,2) =  -cos(phi)*Gtra_interp(2,2);
                Gtra_rot_1(2,3) =  Gtra_interp(2,3);
                Gtra_rot_1(3,1) =  cos(phi)*Gtra_interp(3,1);
                Gtra_rot_1(3,2) =  sin(phi)*Gtra_interp(3,2);
                Gtra_rot_1(3,3) =  Gtra_interp(3,3);
                
                Gtra = [cos(phi) -sin(phi) 0; sin(phi) cos(phi) 0; 0 0 1]*Gtra_rot_1/(4*pi*k1^2);

            case 'ZPlane'
                Gtra = zeros(length(y),length(x),3,3);
                rhomax = max([sqrt((x(end)-x0)^2+(y(end)-y0)^2),sqrt((x(1)-x0)^2+(y(end)-y0)^2),...
                                  sqrt((x(end)-x0)^2+(y(1)-y0)^2),sqrt((x(1)-x0)^2+(y(1)-y0)^2)]);
                rho = linspace(0,rhomax,101);
                rho = rho(2:end);

                Gtra_temp_1 = zeros(9,length(rho));
                Gtra_temp_2 = zeros(9,length(rho));
                Gtra_temp_3 = zeros(9,length(rho));
                
               for i = 1:length(rho)
                    Gtra_temp_1(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_1(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun4rho'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);                               
                    Gtra_temp_1(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2phi'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_1(2,i)  = Gtra_temp_1(1,i);
                    Gtra_temp_1(5,i)  = Gtra_temp_1(4,i);
                    Gtra_temp_1(6,i)  = 0;
                    Gtra_temp_1(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun2z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_1(8,i)  = Gtra_temp_1(7,i);
                    Gtra_temp_1(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun4z'),...
                                                      0,k1,'MaxIntervalCount',100,'RelTol',reltol,'AbsTol',abstol);                                          
                
                    Gtra_temp_2(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_2(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun4rho'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);                               
                    Gtra_temp_2(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2phi'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_2(2,i)  = Gtra_temp_2(1,i);
                    Gtra_temp_2(5,i)  = Gtra_temp_2(4,i);
                    Gtra_temp_2(6,i)  = 0;
                    Gtra_temp_2(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun2z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_2(8,i)  = Gtra_temp_2(7,i);
                    Gtra_temp_2(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun4z'),...
                                                      k1,k2,'MaxIntervalCount',400,'RelTol',reltol,'AbsTol',abstol);                                          
                
                    Gtra_temp_3(1,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',1e4*reltol,'AbsTol',abstol);
     
                    Gtra_temp_3(3,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun4rho'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);                               
                    Gtra_temp_3(4,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back,eps_sub,lambda,krho,rho(i),z,z0,'fun2phi'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',1e4*reltol,'AbsTol',abstol);
                    Gtra_temp_3(2,i)  = Gtra_temp_3(1,i);
                    Gtra_temp_3(5,i)  = Gtra_temp_3(4,i);
                    Gtra_temp_3(6,i)  = 0;
                    Gtra_temp_3(7,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun2z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);
                    Gtra_temp_3(8,i)  = Gtra_temp_3(7,i);
                    Gtra_temp_3(9,i)  = quadgk(@(krho)GF_Cylindrical_functionhandle(eps_back, eps_sub,lambda,krho,rho(i),z,z0,'fun4z'),...
                                                      k2,kmax,'MaxIntervalCount',kmax_n,'RelTol',reltol,'AbsTol',abstol);                                          
                end 
                
                Gtra_temp = Gtra_temp_1 + Gtra_temp_2 + Gtra_temp_3; 
                
                Gtra_temp1_0  = interp1(rho,Gtra_temp(1,:),0,'spline','extrap');
                Gtra_temp3_0  = interp1(rho,Gtra_temp(3,:),0,'spline','extrap');
                Gtra_temp4_0  = interp1(rho,Gtra_temp(4,:),0,'spline','extrap');
                Gtra_temp2_0  = Gtra_temp1_0;
                Gtra_temp5_0  = Gtra_temp4_0;
                Gtra_temp6_0  = 0;
                Gtra_temp7_0  = interp1(rho,Gtra_temp(7,:),0,'spline','extrap');
                Gtra_temp8_0  = Gtra_temp7_0;
                Gtra_temp9_0  = interp1(rho,Gtra_temp(9,:),0,'spline','extrap');
                
                rho = [0,rho];

                Gtra_temp_new(1,:)  =  [Gtra_temp1_0,Gtra_temp(1,:)];
                Gtra_temp_new(2,:)  =  [Gtra_temp2_0,Gtra_temp(2,:)];
                Gtra_temp_new(3,:)  =  [Gtra_temp3_0,Gtra_temp(3,:)];
                Gtra_temp_new(4,:)  =  [Gtra_temp4_0,Gtra_temp(4,:)];
                Gtra_temp_new(5,:)  =  [Gtra_temp5_0,Gtra_temp(5,:)];
                Gtra_temp_new(6,:)  =  [Gtra_temp6_0,Gtra_temp(6,:)];
                Gtra_temp_new(7,:)  =  [Gtra_temp7_0,Gtra_temp(7,:)];
                Gtra_temp_new(8,:)  =  [Gtra_temp8_0,Gtra_temp(8,:)];
                Gtra_temp_new(9,:)  =  [Gtra_temp9_0,Gtra_temp(9,:)];
                
                phi = linspace(-pi,pi,91);
                [RHO,PHI]=meshgrid(rho,phi);

                Gtra_temp1_2D_Cy = repmat(Gtra_temp_new(1,:), length(phi), 1);
                Gtra_temp2_2D_Cy = repmat(Gtra_temp_new(2,:), length(phi), 1);
                Gtra_temp3_2D_Cy = repmat(Gtra_temp_new(3,:), length(phi), 1);
                Gtra_temp4_2D_Cy = repmat(Gtra_temp_new(4,:), length(phi), 1);
                Gtra_temp5_2D_Cy = repmat(Gtra_temp_new(5,:), length(phi), 1);
                Gtra_temp6_2D_Cy = repmat(Gtra_temp_new(6,:), length(phi), 1);
                Gtra_temp7_2D_Cy = repmat(Gtra_temp_new(7,:), length(phi), 1);
                Gtra_temp8_2D_Cy = repmat(Gtra_temp_new(8,:), length(phi), 1);
                Gtra_temp9_2D_Cy = repmat(Gtra_temp_new(9,:), length(phi), 1);

                COSPHI = repmat(cos(phi.'),1,length(rho));
                SINPHI =  repmat(sin(phi.'),1,length(rho)); 
                
                Gtra_temp1_2D_Cy2Ca = COSPHI.*COSPHI.*Gtra_temp1_2D_Cy - SINPHI.*SINPHI.*Gtra_temp4_2D_Cy;
                Gtra_temp2_2D_Cy2Ca = COSPHI.*SINPHI.*Gtra_temp2_2D_Cy + SINPHI.*COSPHI.*Gtra_temp5_2D_Cy;
                Gtra_temp3_2D_Cy2Ca = COSPHI.*Gtra_temp3_2D_Cy;
                Gtra_temp4_2D_Cy2Ca = SINPHI.*COSPHI.*Gtra_temp1_2D_Cy + COSPHI.*SINPHI.*Gtra_temp4_2D_Cy;
                Gtra_temp5_2D_Cy2Ca = SINPHI.*SINPHI.*Gtra_temp2_2D_Cy - COSPHI.*COSPHI.*Gtra_temp5_2D_Cy;
                Gtra_temp6_2D_Cy2Ca = SINPHI.*Gtra_temp3_2D_Cy;
                Gtra_temp7_2D_Cy2Ca = COSPHI.*Gtra_temp7_2D_Cy;
                Gtra_temp8_2D_Cy2Ca = SINPHI.*Gtra_temp8_2D_Cy;
                Gtra_temp9_2D_Cy2Ca = Gtra_temp9_2D_Cy;
                
                [XM,YM] = meshgrid (x,y);
                
                Gtra_temp1_2D_Ca = interp2(RHO,PHI,real(Gtra_temp1_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp1_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gtra_temp2_2D_Ca = interp2(RHO,PHI,real(Gtra_temp2_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp2_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gtra_temp3_2D_Ca = interp2(RHO,PHI,real(Gtra_temp3_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp3_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gtra_temp4_2D_Ca = interp2(RHO,PHI,real(Gtra_temp4_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp4_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));

                Gtra_temp5_2D_Ca = interp2(RHO,PHI,real(Gtra_temp5_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp5_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
                Gtra_temp6_2D_Ca = interp2(RHO,PHI,real(Gtra_temp6_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp6_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)); 
                       
                Gtra_temp7_2D_Ca = interp2(RHO,PHI,real(Gtra_temp7_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp7_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
                Gtra_temp8_2D_Ca = interp2(RHO,PHI,real(Gtra_temp8_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp8_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
                Gtra_temp9_2D_Ca = interp2(RHO,PHI,real(Gtra_temp9_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0)) + ...
                           1i.*interp2(RHO,PHI,imag(Gtra_temp9_2D_Cy2Ca),sqrt((XM-x0).^2+(YM-y0).^2),atan2(YM-y0,XM-x0));
                       
               
               Gtra(:,:,1,1) = 1/(4*pi*k1^2)*Gtra_temp1_2D_Ca;
               Gtra(:,:,1,2) = 1/(4*pi*k1^2)*Gtra_temp2_2D_Ca;
               Gtra(:,:,1,3) = 1/(4*pi*k1^2)*Gtra_temp3_2D_Ca;
               Gtra(:,:,2,1) = 1/(4*pi*k1^2)*Gtra_temp4_2D_Ca;
               Gtra(:,:,2,2) = 1/(4*pi*k1^2)*Gtra_temp5_2D_Ca;
               Gtra(:,:,2,3) = 1/(4*pi*k1^2)*Gtra_temp6_2D_Ca;
               Gtra(:,:,3,1) = 1/(4*pi*k1^2)*Gtra_temp7_2D_Ca;
               Gtra(:,:,3,2) = 1/(4*pi*k1^2)*Gtra_temp8_2D_Ca;
               Gtra(:,:,3,3) = 1/(4*pi*k1^2)*Gtra_temp9_2D_Ca;
               
           end
end
