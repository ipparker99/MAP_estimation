function ni_flat_top_MAP(trialNum)


% Initial guess for learned parameters
consts = load("ni_constants.mat");
lnkf = consts.mu_lnkf;
lnCf = consts.mu_lnCf;
lnhf = consts.mu_lnhf;
lnks = consts.mu_lnks;
lnCs = consts.mu_lnCs;
lnkappaT = consts.mu_lnkappaT;
lnell = ones(4,1).*consts.mu_lnell;
x0 = [lnkf; lnCf; lnhf; lnks; lnCs; lnkappaT];

% data setup
data = load("ni_data_stats.mat");
data.kappa_mu = data.kappa_mu{trialNum};
data.mu = data.mu{trialNum};
data_ws.f = data.f;
data_ws.Xprobe = data.Xprobe;
data_ws.T = data.T;
data_ws.mu = data.mu(:,1,:,:);
data_ws.kappa_mu = data.kappa_mu(:,1,:,:);
x_max = calculate_x_max(x0(4), x0(5), data_ws.f, data_ws.Xprobe);

% optimizer options
options = optimoptions("fminunc", Display="iter-detailed", ...
    SpecifyObjectiveGradient=true, ...
    FiniteDifferenceType="central", ...
    StepTolerance=1e-10, FunctionTolerance=1e-10, ...
    MaxFunctionEvaluations=100, Algorithm="quasi-newton", MaxIterations=100);


% set up objective function
obj_fun = @(x, x_max) format4optim( ...
    @(xi) nl_posterior( ...
        xi(1), xi(2), xi(3), ...
        xi(4), xi(5), xi(6), lnell, data_ws, x_max ...
    ), x ...
);

% checkGradients call
[~, err_ind] = checkGradients(@(x) obj_fun(x, x_max), x0, options, "Display","on");
end

function x_max = calculate_x_max(lnks, lnCs, f, Xprobe)
    Ds = exp(get_val(lnks)-get_val(lnCs)); % mm^2/s
    Lths = sqrt(reshape(Ds,1,1,[]) ./ pi ./ reshape(f,1,1,1,1,[])); % um
    x_max = max(5*max(sqrt(sum(Xprobe.^2, 2))), 2*Lths);
end

function psi = nl_posterior(lnkf, lnCf, lnhf, lnks, lnCs, lnkappaT, lnell, data, x_max)
    %% DATA
    T = data.T;
    f = data.f;
    Xprobe = data.Xprobe; 
    Nx = 160;
    
    %% OTHER DETERMINISTIC PARAMS
    consts = load("ni_constants.mat");
    lnaf = consts.lnaf;
    lnas = consts.lnas;
    logitRf = consts.logitRf;
    logitRs = consts.logitRs;
    lnRth = consts.lnRth;

    sx = consts.sx;
    sy = consts.sy;
    P = consts.P;

    if isempty(x_max)
        x_max = calculate_x_max(lnks, lnCs, f, Xprobe);
    end

    %% LIKELIHOOD
    % Ψ(ϕ|x)
    T0tilde = ForwardModel("iso", "iso", true, true).solve( ...
        {lnkf}, {}, lnCf, lnaf, logitRf, lnhf, ...
        {lnks},  {},  lnCs, lnas, logitRs, [], ...
        lnRth, sx^2, sy^2, 0, P, f, x_max, Nx, Xprobe ...
    );
    
    psi = sum_nl_probs(phase(T0tilde));
end


function psi = sum_nl_probs(varargin)
    psi = 0;
    Jac = [];
    for i = 1:length(varargin)
        if isa(varargin{i}, "DesignVariable")
            psi = psi + varargin{i}.value;
            if isempty(Jac)
                Jac = varargin{i}.Jac;
                rootLen = varargin{i}.rootLen;
            else
                Jac = Jac + varargin{i}.Jac;
            end
        else
            psi = psi + varargin{i};
        end
    end
    if ~isempty(Jac)
        psi = DesignVariable(psi, [], rootLen, Jac);
    end
end