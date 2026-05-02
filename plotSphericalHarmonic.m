function plotSphericalHarmonic(l, m)
% PLOTSPHERICALHARMONIC 3D Visualization of complex spherical harmonics Y_l^m
% Input: l - azimuthal quantum number (non-negative integer)
%        m - magnetic quantum number (|m| <= l)
% Plot rule: Radius = |Y_l^m|, Color = phase (HSV colormap)

% Input validation
if abs(m) > l || l < 0 || ~isscalar(l) || ~isscalar(m)
    error('Invalid input: |m| must be ≤ l, and l,m must be integers');
end

% Generate angular grid
N = 200;
theta = linspace(0, pi, N);
phi   = linspace(0, 2*pi, N);
[Theta, Phi] = meshgrid(theta, phi);

% Compute spherical harmonics
Y = calculateYlm(l, m, Theta, Phi);

% Radius = magnitude, Color = phase
r = abs(Y);
phase = angle(Y);

% 3D coordinate transformation
x = r .* sin(Theta) .* cos(Phi);
y = r .* sin(Theta) .* sin(Phi);
z = r .* cos(Theta);

% Create figure and plot
figure('Position',[100,100,800,700]);
surf(x, y, z, phase);

% Basic plot settings
shading interp;
colormap(hsv);
axis equal;
grid on; box on;

% Axis labels and title
xlabel('X'); ylabel('Y'); zlabel('Z');
title(sprintf('Spherical Harmonic Y_{%d}^{%d}',l,m),'FontSize',14);

% Color bar for phase
cb = colorbar;
cb.Label.String = 'Phase (rad)';
clim([-pi, pi]);

end

% Subfunction: Calculate complex spherical harmonics Y_l^m
function Y = calculateYlm(l, m, theta, phi)
% Normalization coefficient
norm = sqrt( (2*l+1)/(4*pi) * factorial(l-abs(m))/factorial(l+abs(m)) );
% Associated Legendre polynomials
P = legendre(l, cos(theta));
P = squeeze(P(abs(m)+1,:,:));
% Condon-Shortley phase convention
if m < 0
    P = P * (-1)^m;
end
% Spherical harmonics
Y = norm * P .* exp(1i * m * phi);
end