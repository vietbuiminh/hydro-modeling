clc; clf; clear all;
%% physical properties
rho = 1000; % water density [kg/m^3]
mu = 1e-3; % dynamic viscosity [Pa s]
g = 9.81; % gravitational acceleration [m/s^2]
k = 1e-10; % intrinsic permeability [m^2]

phi = 0.3; % porosity
alphaVG = 1; % inverse air-entry scale [1/m]
nVG = 2; % pore-size shape parameter
mVG = 1 - 1/nVG;
lVG = 0.5; % pore-connectivity parameter
theta_s = phi; % saturated water content (= porosity)
theta_r = 0.05; % irreducible (or equivalently residual) water content;

%% model domain
Lx = 100; % [m]
Ly = 50; % [m]

nx = 100; 
ny = 50;
nc = nx * ny;

dx = Lx/nx;
dy = Ly/ny;


%% boundary  conditions
uin = 0.1 / 100 / 60; % [m/s] == 0.1 cm/min   <-- Neumann bounadary, top boundary infiltration flux [m/s]
% hR = 9; % [m] <-- Dirichelet on right boundary
psiB = 0; % bottom boundary pressure head (Dirichelet). 0 implies water table on the bottom boundary

%% Transmissibility matrix
clc
% Kmat = rho*g*k/mu * ones(ny,nx);
kmat = readmatrix('permeability_field.csv');


kmean = mean(log10(kmat(:)));
kstd = std(log10(kmat(:)));

Y = (log10(kmat) - kmean)/kstd;

kmat = kmean + 0.8*Y;

KmatSat = rho*g/mu * 10.^kmat;


%% initial setting
t = 0; % initial time
tEnd = 30 * 24 * 60 * 60; % 3 days: final time step of simulation
maxPicard = 50; % maximum number of Picard iteration
dt = 60; % initial time step of simulation [ 1 min]

dtPlot = 0.1 * 24 * 60 *60; % time step for visualization [0.1 day]
tNextPlot = t + dt; % next time point of visualization

psiMat_n = -3 * ones(ny,nx); % initial guess of pressure head
[theta_n,Kr,C]=propertiesVG(psiMat_n,theta_s,theta_r,alphaVG,nVG,mVG,lVG);

while t < tEnd

    dt = min(dt, tNextPlot-t);
    psiMat_k = psiMat_n;
    converged = false;

    for k=1:maxPicard % Picard iteration
        %% theta_k: water content at iteration k
        %%  C_k: water content (theta) gradient w.r.t pressure head (psi)
        [theta_k,Kr_k,C_k]=propertiesVG(psiMat_k,theta_s,theta_r,alphaVG,nVG,mVG,lVG);

        %% Tmat_k: Transmissibility matrix at iteration k
        Kmat = KmatSat.*Kr_k;

        K_har_x = (1./Kmat(:,1:nx-1) + 1./Kmat(:,2:nx)).^(-1);
        K_har_y = (1./Kmat(1:ny-1,:) + 1./Kmat(2:ny,:)).^(-1);
        
        TLmat = nan(ny,nx);
        TLmat(:,1) = 0; % no flow boundary (impermeable)
        TLmat(:,2:nx) = 2/dx*dy * K_har_x;
        
        TRmat = nan(ny,nx);
        TRmat(:,nx) = 0; % no flow boundary (impermeable)
        TRmat(:,1:nx-1) = 2/dx*dy * K_har_x;
        
        TUmat = nan(ny,nx);
        TUmat(1,:) = 0; % fixed infiltration rate
        TUmat(2:ny,:) = 2/dy*dx * K_har_y;
        
        TDmat = nan(ny,nx);
        TDmat(ny,:) = 2/dy*dx*Kmat(ny,:);
        TDmat(1:ny-1,:) = 2/dy*dx * K_har_y;
        
        TL = TLmat(:);
        TR = TRmat(:);
        TU = TUmat(:);
        TD = TDmat(:);
        
        TC = TL + TR + TU + TD;
        
        TD(ny:ny:end) = 0;

        % Tmat = diag(TC,0) + diag(-TL(ny+1:nc),-ny) + diag(-TU(2:nc),-1)...
        %     +diag(-TD(1:nc-1),1) + diag(-TR(1:nc-ny),ny);
    
        Tmat_k = sparse(1:nc,1:nc,TC,nc,nc) ...
            +  sparse([ny+1:nc], [1:nc-ny],-TL(ny+1:nc),nc,nc) ...
            +  sparse([2:nc],[1:nc-1],-TU(2:nc),nc,nc)...
            +  sparse([1:nc-1],[2:nc],-TD(1:nc-1),nc,nc)...
            +  sparse([1:nc-ny],[ny+1:nc],-TR(1:nc-ny),nc,nc);

        %% RHS vector b
        bmat = zeros(ny,nx);
        bmat(1,:) = uin*dx;
        bmat(ny,:) = TDmat(ny,:)*psiB;
        
        bmat = bmat + (TUmat - TDmat)*dy;
        bmat(ny,:) = bmat(ny,:) + TDmat(ny,:)*dy/2;

        b_k = bmat(:);
        %% residual
        residual = b_k - Tmat_k*psiMat_k(:) - dx*dy/dt *(theta_k(:)-theta_n(:));

        %% A matrix
        A = dx*dy/dt * sparse(1:nc,1:nc,C_k(:),nc,nc) + Tmat_k;

        %% dpsi
        dpsi = A\residual;

        psiMat_k = psiMat_k + reshape(dpsi,ny,nx);

        %% check convergence
        if max(abs(dpsi(:))) < 1e-6
            converged = true;
            break;
        end
    end
    if ~converged
        dt = dt/2;
    elseif converged
        t = t+dt;
        dt = 1.3 * dt;
        psiMat_n = psiMat_k;
        [theta_n,Kr_k,C_k]=propertiesVG(psiMat_n,theta_s,theta_r,alphaVG,nVG,mVG,lVG);
    end

    %% visualization
    if t >= tNextPlot
        
        subplot(311)
        imagesc(log10(KmatSat)); colorbar;
    
        axis equal tight
    
        subplot(312)
        imagesc(psiMat_n); colorbar;
        axis equal tight;
        title('pressure head')
        caxis([-3 0])
    
        subplot(313)
        imagesc(theta_n); colorbar;
        axis equal tight;

        caxis([theta_r theta_s])

        title(sprintf('water content - time: %.1f day',t/60/60/24))

        hold on;
    
        xlabel('x [m]');
        ylabel('y [m]');
        axis equal tight;

        drawnow;

        tNextPlot = tNextPlot + dtPlot;
    end


end


function [theta,Kr,C] = propertiesVG(psiMat,theta_s,theta_r,alphaVG,nVG,mVG,lVG)
theta = theta_s * ones(size(psiMat));
Kr = ones(size(psiMat));
C = zeros(size(psiMat));

indUnsat = psiMat < 0;
apsi = alphaVG*(-psiMat(indUnsat));
Se = (1+apsi.^nVG).^(-mVG); % effective saturation
theta(indUnsat) = theta_r+(theta_s-theta_r)*Se;
Kr(indUnsat) = Se.^lVG .* ( 1-(1-Se.^(1/mVG)).^mVG).^2;
C(indUnsat) = (theta_s-theta_r)*mVG*nVG*alphaVG*(apsi).^(nVG-1).*(1+apsi.^nVG).^(-mVG-1);
end


