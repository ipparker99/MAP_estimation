% Graphite film properties
Kf = 24;         % thermal conductivity (W/m/K)
Df = 15.1E-06;   % thermal diffusivity (m^2/s)
Cf = Kf/Df;      % volumetric heat capacity (J/m^3/K)
af = 3.4385E+07; % optical absorption coefficient (1/m)
Rf = 0.32;       % optical reflectivity, R in [0,1]
hf = 2e-6;       % thickness (m)


% Nickel substrate properties
Ks = 60.7;       % thermal conductivity (W/m/K)
Ds = 14.9E-06;   % thermal diffusivity (m^2/s)
Cs = Ks/Ds;      % volumetric heat capacity (J/m^3/K)
as = 8.2547E+07; % optical absorption coefficient (1/m)
Rs = 0.63;       % optical reflectivity
hs = 1.5e-3;     % thickness (m)


% Substrate thermal condutivity tensor (isotropic configuration)
Ks11 = Ks; Ks12 =  0; Ks13 =  0;
Ks21 =  0; Ks22 = Ks; Ks23 =  0;
Ks31 =  0; Ks32 =  0; Ks33 = Ks;


% Heat source properties
ry = 100E-06; % laser radius in y direction (m)
rx = 122E-06; % laser radius in x-direction due to lzang
P = 1; % laser power (W)
freq = 15; % modulation frequency (Hz)

% Thermal contact resistance
Rth = 0; % no contact resistance

% Temperature
T = 300; % (K)

save("ni_simulation_properties.mat")