clc, clear all; close all;
% Parameters
rhoprime = 10;
phiprime =pi/2;
alpha = pi/3 ; 

%Constants
eta0 = 376.730313;        % free-space wave impedance [ohms]
lambda = 1;               % work in normalized wavelength units (λ = 1)
k = 2*pi/lambda;          % wavenumber
krhop = rhoprime * k;

Nmax = 3*ceil(krhop);
if(Nmax < 10)
    Nmax = 10;
end

mp = 0:Nmax;
nup = mp*pi/2/(pi-alpha);
Hnu2krhop = besselh(nup,2,krhop) .* cos(nup*(phiprime-alpha));
Jnukrhop = besselj(nup,krhop) .* cos(nup*(phiprime-alpha));

kappa = 2*ones(Nmax+1,1);
kappa(1) = 1;

%Build the series
N = 201;
Xmx = 4;
f = 2.998e8;

% Grid and rho
x = linspace(-Xmx, Xmx, N);
y = linspace(-Xmx, Xmx, N);
[X,Y] = meshgrid(x,y);
rho = hypot(X,Y);               % rho = sqrt(x^2 + y^2) centered at (0,0)
Hz = zeros(N,N);

for iy = 1:N
    for ix = 1:N
        krho = k*sqrt(X(ix,iy)^2 + Y(ix,iy)^2);
        phi = atan2(Y(ix,iy),X(ix,iy));
        sum = 0;
        if(abs(phi) > alpha)
            if(phi < 0)
                phi = phi + 2*pi;
            end
                    
            if(krho < krhop)    
                for m = 0:Nmax
                    nu = m*pi/2/(pi-alpha);
                    sum = sum + kappa(m+1)*Hnu2krhop(m+1)*besselj(nu,krho)*cos(nu*(phi-alpha));
                end
            else  
                for m = 0:Nmax
                    nu = m*pi/2/(pi-alpha);
                    sum = sum + kappa(m+1)*besselh(nu,2,krho) * Jnukrhop(m+1)*cos(nu*(phi-alpha));
                end
            end
        end
        Hz(ix,iy) = sum * pi* k / (4*eta0*(pi - alpha));
    end
end
Z0 = real(Hz);
zmax = max(abs(Z0(:)));     

%% Contour Plot
figure;
contourf( X, Y, Z0, 40, 'LineColor','none'); 
axis equal tight
colormap(turbo)
caxis([-zmax zmax])
colorbar
xlabel('x[\lambda]'); ylabel('y [\lambda]');
title('$H_z (\rho,t) ; \phi'' = \frac{\pi}{2}$; $\alpha=\frac{\pi}{3}$','Interpreter','latex','FontSize',14);
set(gca,'Fontsize', 13);

%% Upper Surface Plot
UpperSurfacePlotWedge;