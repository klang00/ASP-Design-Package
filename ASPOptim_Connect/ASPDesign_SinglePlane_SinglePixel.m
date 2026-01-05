%% Angle Sensitive Pixel Inverse Design Script: 3D Position Variation
% This runscript performs individual optimization of angular sensitive pixel structures for single
% monochromatic, linearly polarized, and single plane of incidence
% illumination.

% The designable structure is initialized with a fixed particle number,
% particle diameter, particle materials, and particle coating thickness.

% The pixel geometry is initialized with active region depth and transverse
% dimensions ARx and ARy

% The desired linear angle sensitivity curve can have its slope
% and vertical offset adjusted.


clc; clear all; close all;

%% Global start time
tStartGlobal = tic;

%% Inputs
eps_back = 1^2; % Background medium relative permittivity

%Particle properties:
numParts       = 5;        % Number of particles
particleDia    = 100e-9;    % Default diameter (m)
particleGap    = 5e-9;      % Coating thickness (m)
particleMaterial = 'gold';  % Default material
materials(1,1:numParts) = {particleMaterial};

% Pixel Characteristics
x_pitch = 1.2e-6;   % pixel pitch in x
y_pitch = 1.2e-6;   % pixel pitch in y
ARdepth = 200e-9;   % Depth of active region
ARx = 0.2e-6;       % Active region width in x (assumed centered)
ARy = 0.2e-6;        % Active region width in y (assumed centered)

% Design Volume Dimensions
x_width = 0.5e-6;
y_width = 0.5e-6;
z_height = 0.3e-6;

% Angle Sensitivty Curve
slope = 1;
offset = 0.5;
% Substrate properties
sub.exists = false;

% Incident field properties

%Incident field properties
Einc.type = 'PlaneWave'; %General type of incident field - can be 'PlaneWave', 'Evanescent', 'SlabWaveguide', 'MATFile'
Einc.amp = 1; %Field amplitude
Einc.lambda = 600e-9; %meters %1550
Einc.theta = [];
Einc.thetaRange = pi + linspace(-pi./4,pi./4,9); %+/- 45 degrees
Einc.modeIndex = 0;
Einc.phi = []; %azimuthal angle from x-axis
Einc.phiRange = 0;
Einc.polarization = 's'; %'s' for TE;  'p' for TM
Einc.matFile = [];
% Computational parameters
comp.solveDDAwithSub = false;

% Output toggles
textOutput = false;
plotField  = true;

% Optimization variable type:
% Options: '3DFixedDiameter', '3DVariableDiameter', '3DVariableMaterial'
whatIsVariable = '3DFixedDiameter';

% File paths
sharedFuncsPath   = '..\SharedFuncs';
sharedOptimFuncs  = '..\GeneralOptimFuncs';
currentTimeStr    = char(datetime('now'), "yyyy-MM-dd-hh-mm-ss");
outputDataFolder  = ['..\OutputData\' currentTimeStr];
outputFilenameFormat = '\\%04dParticleStructureForASP%03d.mat';

%% Setup
addpath(sharedFuncsPath);
addpath(sharedOptimFuncs);
mkdir(outputDataFolder);
DefineMaterials();

%% Domain setup
zmin = particleDia/2 + particleGap;
xfov = x_width - particleDia;
yfov = y_width - particleDia;
zfov = z_height - particleDia;

%% Optimization loop
K = 1; % Multiple runs to avoid local minima
w1 = 10; w2 = 10; % Cost function weights

for k = 1:K
    % Generate initial structure depending on variable type
    [xis,yis,zis] = SetInitialStructure(numParts, particleDia, ...
        particleGap, xfov, yfov, zfov, zmin);
    % Build optimization vector (positions always included, diameters/materials optional)
   optimVars = [xis,yis,zis]'.*1e9; % Normalized units of nanometers

    % Define bounds based on variable type
    [lb,ub,typicalx] = SetBounds(numParts, whatIsVariable, xfov, yfov, ...
        zfov, zmin, [], []);

    % Optimization options
    options = optimoptions(@fmincon, ...
        'Diagnostics','on', ...
        'Display','iter', ...
        'MaxFunctionEvaluations',5e4, ...
        'MaxIterations',1000, ...
        'OutputFcn',@(vars,ovals,state) PlotStructure(vars,ovals,state,...
        materials,numParts,whatIsVariable,particleDia,xfov,yfov,zfov,zmin,1), ...
        'PlotFcns',@optimplotfval, ...
        'SpecifyObjectiveGradient',true); % Adjoint gradient provided

    % Run optimization
    optimizedVars = fmincon(...
        @(vars) CostFuncASP03(vars,materials,Einc,eps_back,sub,...
        numParts,whatIsVariable,zmin,particleDia,plotField,textOutput,...
        comp,x_pitch,y_pitch,ARdepth,ARx,ARy,w1,w2,slope,offset,particleGap),...
        optimVars,[],[],[],[],lb,ub, ...
        [],options);

    % Save results
    save([outputDataFolder sprintf(outputFilenameFormat,numParts,k)], ...
        'optimVars','optimizedVars','numParts','particleDia','particleGap', ...
        'Einc','xfov','yfov','zfov','eps_back','sub','whatIsVariable','zmin','comp','w1','w2');
end