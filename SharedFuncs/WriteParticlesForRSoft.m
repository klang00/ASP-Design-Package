ddaFile = 'D:\Documents\Research\MyOwnNotes\DDA\OutputData\2025-06-20-12-05-23\0140ParticleStructureForPointFocusing.mat';
noparFile = 'D:\Documents\Research\MyOwnNotes\RSoft\BenchmarkingForDDA\Focusing.ind'; %RSoft Template file
newFile = 'D:\Documents\Research\MyOwnNotes\RSoft\BenchmarkingForDDA\0140Particle.ind'; %Name of new RSoft file to create
backgroundIndex = 1; %Refractive index of background used in RSoft Template

%Load particle structure designed via inverse DDA:
%Key variables include centers, diameters, materials, and Einc.lambda
load(ddaFile);
[N,~] = size(centers); %Number of particles

%Load material library:
load('D:\Documents\Research\MyOwnNotes\DDA\GitHubSandboxDDA2024\FocusOptim\material_parameters.mat');
numMats = length(mats);

%Compute particle refractive indices using material parameters library:
refractiveIndex = zeros(1,N);
for p=1:N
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
        epsilon = interp1(mats(m).wlrange, mats(m).ep, Einc.lambda,'linear','extrap') + ...
            1i*interp1(mats(m).wlrange, mats(m).epp, Einc.lambda,'linear','extrap');
        refractiveIndex(p) = sqrt(epsilon);
        if imag(refractiveIndex(p)) < 0
            refractiveIndex(p) = - refractiveIndex(p);
        end
        
    elseif strcmp(mats(m).type, 'shell')
        error(['Shell functionality not yet implemented. Refer to ' ...
            'ComputePolarizabilities.m for ideas on how to impement.']);
    end
end

%Write Rsoft file
copyfile(noparFile,newFile);
fid = fopen(newFile, 'at');  %Append to this file

n0 = 2; %Number of preexisting components in noparFile

for n=1:N
    fprintf(fid,'\n');    
    fprintf(fid,'lens %d\n',n0+n);
    fprintf(fid,'\tcolor = 8\n');
    fprintf(fid,'\tshape = LENS_SPHERICAL\n');
    fprintf(fid,'\trfront = %d\n', diameters(n)*1e6/2);
    fprintf(fid,'\trback = %d\n', -diameters(n)*1e6/2);
    fprintf(fid,'\tbegin.x = %d\n',centers(n,1)*1e6);
    fprintf(fid,'\tbegin.y = %d\n',centers(n,2)*1e6);
    fprintf(fid,'\tbegin.z = %d\n',centers(n,3)*1e6);
    fprintf(fid,'\tbegin.height %d\n', diameters(n)*1e6);
    fprintf(fid,'\tbegin.width %d\n', diameters(n)*1e6);
    fprintf(fid,'\tbegin.delta = %d\n', real(refractiveIndex(n))-backgroundIndex);
    fprintf(fid,'\tbegin.alpha = %d\n', imag(refractiveIndex(n)));
    fprintf(fid,'end lens\n');
end

fclose(fid);