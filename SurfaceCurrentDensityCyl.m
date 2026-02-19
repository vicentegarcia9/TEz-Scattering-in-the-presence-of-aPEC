phi = linspace(0, 2*pi, numPhi);

%Building the series
summand = (1./(1j).^n) .* (kappa ./ Hprime);       % (Nmax+1)x1
Cn   = summand .* ones(1, numPhi);                 % broadcast across phi
cosn = cos(n.*(phi-phiprime));                     % (Nmax+1) x numPhi
S= sum(Cn .* cosn); 

Jphi = (2j/(pi*eta0*ka)) * S;   % complex; plot magnitude and real/imag if desired

%Plots
figure;
plot(phi/pi, abs(Jphi), 'LineWidth', 1.5); grid on;
xlabel('\phi [\pi *rad]'); 
xtickformat('%.2g\\pi')
ylabel('|J_{\phi}| [A/m]');
title('Surface Current Density $J_{\phi}(\frac{\pi}{2})$','Interpreter','latex');
set(gca,'Fontsize',13);