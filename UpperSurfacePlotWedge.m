rhop = 10;
phip = 3*pi/4;

% Constants
eta0 = 376.730313;        % free-space wave impedance [ohms]
lambda = 1;               % work in normalized wavelength units (λ = 1)
k = 2*pi/lambda;  % wavenumber
numRho = 201;
rho = linspace(0, 3, numRho);

krhop = rhop * k;

Nmax = 2*ceil(krhop);
if(Nmax < 10)
    Nmax = 10;
end

% alpha = pi/6 
alpha = pi/6;

Jr1 = zeros(numRho,1);
for i = 1:numRho
    sum = 0;
    krho = k*rho(i);

    kappa = 1;
    for m = 0:Nmax
        nu = m*pi/2/(pi-alpha);
        sum = sum + kappa*besselh(nu,2,krhop)*besselj(nu,krho)*cos(nu*(phip-alpha));
        kappa = 2;
    end
    Jr1(i) = -sum*pi*k/4/(pi-alpha)/eta0;
end

% alpha = pi/3 
alpha = pi/3;

Jr2 = zeros(numRho,1);
for i = 1:numRho
    sum = 0;
    krho = k*rho(i);

    kappa = 1;
    for m = 0:Nmax
        nu = m*pi/2/(pi-alpha);
        sum = sum + kappa*besselh(nu,2,krhop)*besselj(nu,krho)*cos(nu*(phip-alpha));
        kappa = 2;
    end
    Jr2(i) = -sum*pi*k/4/(pi-alpha)/eta0;
end

alpha = pi/2;

Jr3 = zeros(numRho,1);
for i = 1:numRho
    sum = 0;
    krho = k*rho(i);

    kappa = 1;
    for m = 0:Nmax
        nu = m*pi/2/(pi-alpha);
        sum = sum + kappa*besselh(nu,2,krhop)*besselj(nu,krho)*cos(nu*(phip-alpha));
        kappa = 2;
    end
    Jr3(i) = -sum*pi*k/4/(pi-alpha)/eta0;
end


% --- Plots ---
figure;
plot(rho, abs(Jr1), 'LineWidth', 1.5);
hold on 
plot(rho, abs(Jr2), 'LineWidth', 1.5);
plot(rho, abs(Jr3), 'LineWidth', 1.5);
legend('\alpha=\pi/6','\alpha=\pi/3','\alpha=\pi/2');
xlabel('\rho [\lambda]'); ylabel('|J_{\rho}(\rho)| [A/m]');
title('Surface Current Density')
set(gca,'FontSize',14);



