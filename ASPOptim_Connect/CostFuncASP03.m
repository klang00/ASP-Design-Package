%This cost function optimizes for a linear pixel signal as a function
%of incidence angle theta, when phi=0 or phi=pi. It uses the adjoint
%method.

%vars is the vector of the concatenation of all optimization variables:
%  centers: a 3N length vector of the x,y,z coordinates of each particle:
%          [x1;x2;...;xN;y1;y2;...yN;z1;z2;...zN]
%  diameters: an N length vector of the diameters of each particle
%
%materials is the cell array of strings representing particle materials
%Einc is a structure describing the incident field it has the following
%fields:
%  .amp %Field amplitude
%  .lambda %wavelength, in meters
%  .phi %angle of incidence in spherical coordinates
%  .polarization %may be either 's' or 'p'
%  .theta %angle of incidence in spherical coordinates
%  .type %General type of incident field, may be 'PlaneWave', or
%         'Evanescent'
%
%eps_back is the background epsilon
%sub is a data structure with the elements:
%  .exists: flag for whether or not the simulation includes a substrate
%  .eps_waveguide
%  .eps_sub
%  .waveguide_height
%N is number of particles
%z_coord is z-coordinate of particles if they are constrained to a plane
%plotField is a flag for whether or not to plot the E-field
%textOutput is a flag for whether to return text output 

%comp is a struct with these fields:
% .solveDDAwithSub is a flag for whether to calculate substrate reflections
%    when solving the DDA problem.
% .dxFactor is the number of points per wavelength to use in Greens func calc
% .minNumPoints is the minimum number of points to use in Greens func calc

function [cost,gradf] = CostFuncASP03(vars, materials, Einc, eps_back, sub, N, ...
    whatIsVariable, z_coord, fixedDia, plotField, textOutput, comp,x_pitch,...
    y_pitch,activezDepth,ARx,ARy,w1,w2,slope,offset,pGap)
%% Preliminaries

[centers,diameters_vect] = UnpackOptimVars(vars,N,whatIsVariable,z_coord,fixedDia);
diameters = num2cell(diameters_vect);

mu = 1;
mu0 = 4*pi*1e-7; %m kg s^-2 A^-2
eps0 = 8.854188e-12; %F/m

%% Compute Alphas
alphas = ComputePolarizabilities(materials,diameters,Einc.lambda,eps_back);
if textOutput
    fprintf('%d incident directions. Computing direction: %04d...',...
        length(Einc.thetaRange)*length(Einc.phiRange), 1);
end

activePower = zeros(length(Einc.phiRange),length(Einc.thetaRange));
EincAtParticles = zeros(length(Einc.thetaRange),length(Einc.phiRange),N,3);
pvecs = zeros(length(Einc.thetaRange),length(Einc.phiRange),N,3);

for th = 1:length(Einc.thetaRange)
    for ph = 1:length(Einc.phiRange)
        [Einc.phi, Einc.theta] = RegularizePhiAndTheta(Einc.phiRange(ph),...
            Einc.thetaRange(th));

        %        Compute incident field evaluated at each dipole location, as well as dipole moments of the sources:
        switch Einc.type
            case 'PlaneWave'
                EincAtParticles(th,ph,:,:) = IncidentField_PlaneWave(...
                    centers,Einc,eps_back,sub);
            case 'Evanescent'
                EincAtParticles(th,ph,:,:) = IncidentField_Evanescent(...
                    centers,Einc,eps_back,sub);
            case 'SlabWaveguide'
                EincAtParticles(th,ph,:,:) = IncidentField_SlabWaveguide(...
                    centers,Einc,eps_back,sub);
            case 'MATFile'
                EincAtParticles(th,ph,:,:) = IncidentField_MATFile(...
                    centers,Einc,eps_back,sub);
            otherwise
                error('Unknown type of incident field.');
        end

        %% Solve for dipole moments using DDA
        % Note: if comp.solveDDAwithSub == false, then this will ignore any
        % back-reflections of the waveguide or substrate.
        [pvecs(th,ph,:,:),Zmatrix] = SolveDDA(centers,alphas,shiftdim(EincAtParticles(th,ph,:,:),2),...
            Einc.lambda,eps_back,sub,comp);

        %% Compute power crossing sensor active area
        fieldsToCompute = 'all'; %may be 'all', 'incident', or 'scattered'
        delta = Einc.lambda/sqrt(eps_back) / 16;
        x = (-ARx/2) : delta : (ARx/2);
        y = (-ARy/2) : delta : (ARy/2);


        [Eobs,Hobs] = ComputeNetField(centers,shiftdim(pvecs(th,ph,:,:),2),x,y,...
            activezDepth,Einc,eps_back,sub,fieldsToCompute,false,comp);
        taPoynting = 1/2*real(cross(Eobs,conj(Hobs),3));
        activePower(ph,th) = sum(sum(-taPoynting(:,:,3))) .*delta.^2; %Only negative z-component matters

        if textOutput
            fprintf('\b\b\b\b\b\b\b%04d...',(th-1)*length(Einc.phiRange) + ph + 1);
        end
    end
end
if textOutput
    fprintf('\n');
end

%% Compute cost function
if length(Einc.phiRange) > 1
    error('For this cost function, only a single value of phi should be used.');
end

%CHANGE FOR DEBUGGING!!!!!!!!!!!!!!!!
desiredNormalSignal = delta^2 .* length(x).*length(y).*(1/2 * sqrt(eps0.*eps_back./(mu0.*mu))); 
line = slope.*(Einc.thetaRange - pi)./pi + offset;
desiredPowers = line.*desiredNormalSignal;


%CHANGE FOR DEBUGGING!!!!!!!!!!!!!!!! 1e37
cost1ScalingFactor = 1e33; %So that optimization functions deal with order 1 values
cost1 = cost1ScalingFactor * sum((activePower(1,:) - desiredPowers).^2) ...
    / length(Einc.thetaRange);

[cost2,Data] = ConnectivityCost(centers,diameters_vect,N,pGap);
cost = w1.*cost1 +  w2.*cost2;


%% Compute cost function gradient using adjoint excitation
if nargout > 1
    grad1 = AdjointGradient_ASP_PositionVary(Einc,centers,alphas,EincAtParticles,...
        pvecs,Zmatrix,eps_back,sub,N,whatIsVariable,comp,...
        x,y,activezDepth,activePower,desiredPowers,cost1ScalingFactor);

    grad2 = CentDifGrad(centers,diameters_vect,N,pGap,1e-4)';

    gradf = w1.*grad1 + w2.*grad2;
end

%% Plot results
if plotField
    %Compute far fields with more theta/phi points
    %Note: If sub.exists, this computation will account for substrate
    %reflections, even when comp.solveDDAwithSub == false.

    % fieldsToCompute = 'scattered'; %may be 'all', 'incident', or 'scattered'

    degAng = 180.*(Einc.thetaRange - pi)./pi;

    figure(5);
    plot(degAng, activePower(1,:)./desiredNormalSignal,'bo-'); hold on;
    plot(degAng, ...
        desiredPowers./desiredNormalSignal, 'ro-'); hold off;
    xlabel('Incidence \theta (rad)');
    ylabel('Pixel signal (a.u.)');
    legend('Structure response','Desired response','Location','NorthWest');

    figure(8);
    histogram(Data.err.*fixedDia.*1e9);
    xlabel('Connectivity Error (nm)');
    ylabel('Counts');
end