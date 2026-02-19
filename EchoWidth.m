%Echo Width
summandEW = kappa .* Jprime ./ Hprime;
Bn = summandEW .* ones(1,numPhi);
cosn = cos(n.*(phi-phiprime));
S = sum(Bn.*cosn,1);

EW = 2/pi*abs(S.^2);
EWdB = 10.0*log10(EW);

figure;
plot(phi/pi, EWdB, 'LineWidth', 1.5); grid on;
xlabel('\phi [\pi *rad]'); 
xtickformat('%.2g\\pi');
ylabel('EchoWidth [dB]');
title('Echo Width at $\phi''=\frac{\pi}{2}$','Interpreter','latex');
set(gca,'FontSize',13);