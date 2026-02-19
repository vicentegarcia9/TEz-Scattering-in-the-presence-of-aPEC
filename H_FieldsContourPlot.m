% Precompute kappa(n) 
n = (0:Nmax).';
kappa = 2*ones(size(n));  kappa(1) = 1;  % kappa(0)=1, else 2

% Compute Bessel Functions
H2 = besselh(n, 2, ka);   
Hprime = zeros(length(n),1);
for i = 2:length(n)
    Hprime(i) = H2(i-1) - (n(i)/ka) * H2(i);
end
Hprime(1) = -H2(2);  

Jnum = besselj(n, ka);   
Jprime = zeros(length(n),1);
for i = 2:length(n)
    Jprime(i) = Jnum(i-1) - (n(i)/ka) * Jnum(i);
end
Jprime(1) = -Jnum(2);  

%% Build the series 
N = 201;
Xmx = 3*a;
f = 2.998e8;

% Grid and rho
x = linspace(-Xmx, Xmx, N);
y = linspace(-Xmx, Xmx, N);
[X,Y] = meshgrid(x,y);
rho = hypot(X,Y);               % rho = sqrt(x^2 + y^2) centered at (0,0)

%Hankel functions need to be converted from krho to x,y for the meshgrid
for iy = 1:N
    for ix = 1:N
        krho = k*sqrt(X(ix,iy)^2 + Y(ix,iy)^2);
        if(krho < ka)
            Hz(ix,iy) = 0;  %Inside PEC tangential fields equal to 0
        else
            phi = atan2(Y(ix,iy),X(ix,iy));  %atan2 used since atan only feasible for 1 cuadrant not 4
            summand = (1j).^n .* kappa .* (besselj(n,krho)...
          -Jprime ./ Hprime .* besselh(n,2,krho)) .* cos(n.*(phi-phiprime));
            Hz(ix,iy) = sum(summand);
        end
    end
end

Z0 = real(Hz);
zmax = max(abs(Z0(:)));

%% Contour Plot
figure;
contourf(X, Y, Z0,40,'LineColor','none'); 
axis equal tight
colormap(turbo)
clim([-zmax zmax])
colorbar
xlabel('x'); ylabel('y');
title('$H_z (\rho,t) ; \phi'' = \frac{\pi}{2} ; ka=10$','Interpreter','latex')
set(gca,'Fontsize',13)