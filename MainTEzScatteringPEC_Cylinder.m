clc, clear all, close all
% User parameters
a_lambda   = 10/ (2*pi);   % cylinder radius in wavelengths (a/λ)
numPhi     = 361;          % angular samples
phiprime= pi/2;

% Constants 
eta0 = 376.730313;        % free-space wave impedance [ohms]
lambda = 1;               % work in normalized wavelength units (λ = 1)
k = 2*pi/lambda;          % wavenumber
a = a_lambda*lambda;      % physical radius
ka = k*a;

Nmax = ceil(3*k*a);
if(Nmax < 10)
    Nmax = 10;
end

%% Compute HFields for Contour Plot
H_FieldsContourPlot;

%% Compute the Surface Current Density
SurfaceCurrentDensityCyl;

%% Compute the echo width
EchoWidth;