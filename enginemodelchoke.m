% Simulazione equazioni ibrido.m
%% SIMULATORE MOTORE IBRIDO (N2O/Paraffina) - FULL PHYSICS
% Questo codice risolve il sistema di equazioni differenziali ordinarie (ODE)
% passo-passo usando il metodo di Eulero esplicito.
% Implementa: Balistica, Dinamica Camera, Blowdown Serbatoio.

clear;clc;

% 1. DEFINIZIONE PARAMETRI E DATI INIZIALI

% --- Parametri di Simulazione ---
dt = 1e-3;                  % Passo temporale molto fine (0.1 ms) per stabilità Pcc
t_max = 15;                 % Tempo massimo simulazione (s)
time = 0:dt:t_max;          % Vettore tempo

% --- Dati Propellenti (N2O + Paraffina) ---
rho_fuel = 920;             % Densità Paraffina [kg/m^3]
C_star = 1400;              % Velocità caratteristica c* [m/s]
gamma_comb = 1.24;          % Gamma gas combusti
T_comb = 2800;              % Temperatura fiamma [K]
R_gas = 290;                % Costante gas combusti [J/kgK]

% --- Parametri Balistici (Legge a*G^n) ---
a = 0.104e-3;               % Coeff. regressione (valore tipico per cera) [m/s]
n = 0.62;                    % Esponente sensibilità al flusso

% --- Geometria Grano (Combustibile) ---
L_grain = 0.17;             % Lunghezza grano [m] (25 cm)
D_port_init = 0.040;        % Diametro port iniziale [m] (45 mm)
r_port = D_port_init / 2;   % Raggio iniziale [m]
V_pre_post = 0.0005;        % Volume pre/post camera (morto) [m^3]

% --- Geometria Ugello (Dimensionato per 1000N @ 25bar) ---
D_throat = 0.0198;           % Diametro gola [m] (19 mm)
A_throat = pi * (D_throat/2)^2; 

V_liquid_init = 7e-3; % 5 Liters
Vu = 2e-3;           % 1 Liter ullage
Vu0=Vu;
V_total = V_liquid_init + Vu;
T = 280;

% massa di liquido inziale
rhoL0 = py.CoolProp.CoolProp.PropsSI('D','Q',0,'T',T,'N2O');
m_l = V_liquid_init * rhoL0;

% Iniettore
Cd = 0.4;                  % Coeff. scarico iniettore
A_inj_max = 2.543e-5;      % Area totale fori iniettore [m^2]
t_valve_open = 0.4;        % Tempo apertura valvola [s]


% --- Constants & Initial Conditions ---
ga = 1.4; 
Pc = 1e5;
A_inj=0;

% Initial Liquid Mass Calculation
rhoL0 = py.CoolProp.CoolProp.PropsSI('D','Q',0,'T',T,'N2O');
ml = V_liquid_init * rhoL0;

% Initial Nitrogen Pressure (P_total - P_sat)
Psat0 = py.CoolProp.CoolProp.PropsSI('P','Q',1,'T',T,'N2O');
Pn0 = 60e5 - Psat0; 
dVudt=0;
dTdt=0;
dmldt=0;


% Pre-allocazione array per velocità
out_Thrust = zeros(1, length(time));
out_P_cc = zeros(1, length(time));
out_P_tank = zeros(1, length(time));
out_OF = zeros(1, length(time));
out_r_port = zeros(1, length(time));
out_mdot_ox = zeros(1, length(time));
R_dot_vect=zeros(1, length(time));
out_Temp = zeros(1, length(time));
out_Vu = zeros(1, length(time));


%fprintf('Avvio simulazione... (Attendere)\n');

% 2. LOOP DI INTEGRAZIONE TEMPORALE (SOLUTORE)

for i = 1:length(time)
    t = time(i);

    %0.   
    Vu = Vu+dVudt*dt;
    T  = T+dTdt*dt;
    ml = ml+dmldt*dt;
   
    
    % 1. Get Fluid Properties from CoolProp
    Psat = py.CoolProp.CoolProp.PropsSI('P','Q',1,'T',T,'N2O');
    rhol = py.CoolProp.CoolProp.PropsSI('D','Q',0,'T',T,'N2O');
    rhov = py.CoolProp.CoolProp.PropsSI('D','Q',1,'T',T,'N2O');
    h_l  = py.CoolProp.CoolProp.PropsSI('H','Q',0,'T',T,'N2O');
    h_v  = py.CoolProp.CoolProp.PropsSI('H','Q',1,'T',T,'N2O');
    Cpl  = py.CoolProp.CoolProp.PropsSI('C','Q',0,'T',T,'N2O');
    
    Lv = h_v - h_l; % Latent heat [J/kg]

    % 2. Pressure Calculation
    Pn = Pn0 * (Vu0 / Vu)^ga;
    Ptot = Pn + Psat;

    % --- B. MODELLO INIETTORE (CON VALVOLA) ---
    % Gestione rampa di apertura valvola
    if t < t_valve_open
        A_inj = A_inj_max * (t / t_valve_open);
    else
        A_inj = A_inj_max;
    end
    
    % Calcolo portata ossidante in condizione di choke

    if Ptot>Psat
        delta_P = Psat - Pc;
    else
        delta_P=Ptot-Pc;
    end
    if delta_P < 0, delta_P = 0; end
    if ml > 0        
            mdot_ox = Cd * A_inj * sqrt(2 * rhol * delta_P);        
    else
        mdot_ox = 0;
    end

    % 4. Rates of Change
    dVudt = mdot_ox / rhol;
    
    % Vaporization mass flow required to maintain saturation in increasing ullage
    mdot_vap = rhov * dVudt; 
    
    % Temperature derivative (Simplified Energy Balance)
    dTdt = -(mdot_vap * Lv) / (ml * Cpl);
    
    % Mass derivative
    dmldt = -mdot_ox - mdot_vap;



    
    
    % --- C. BALISTICA INTERNA (REGRESSIONE GRANO) ---
    % Equazione differenziale: dr/dt = a * G^n
    if mdot_ox > 0
        G_ox = mdot_ox / (pi * r_port^2); % Flusso massico [kg/m^2 s]
        r_dot = a * (G_ox)^n;             % Velocità regressione [m/s]
        R_dot_vect(i)=r_dot;
        % Massa combustibile generata
        A_burn = 2 * pi * r_port * L_grain;
        mdot_fuel = rho_fuel * A_burn * r_dot;
    else
        r_dot = 0;
        mdot_fuel = 0;
        G_ox = 0;
    end
    
    mdot_in = mdot_ox + mdot_fuel;
    
    % --- D. DINAMICA CAMERA DI COMBUSTIONE (dP/dt) ---
    % Equazione differenziale della pressione (Riempimento/Svuotamento)
    
    % 1. Calcolo massa in uscita dall'ugello (Choked Flow)
    % Se P_cc > 1.8 bar circa, l'ugello è in blocco sonico
    mdot_out = (Pc * A_throat) / C_star;
    
    % 2. Calcolo Volume Libero attuale (Aumenta col tempo!)
    V_port = pi * r_port^2 * L_grain;
    V_chamber = V_pre_post + V_port;
    
    % 3. Derivata Pressione: dP/dt = (RT/V) * (m_in - m_out)
    % Nota: Termine correttivo per variazione volume spesso trascurabile, qui omesso
    dP_dt = (R_gas * T_comb / V_chamber) * (mdot_in - mdot_out);
    
    % --- E. INTEGRAZIONE (METODO DI EULERO) ---
    % Aggiornamento variabili di stato
    r_port = r_port + r_dot * dt;
    Pc = Pc + dP_dt * dt;
    
    % Sicurezze numeriche
    if Pc < 1e5, Pc = 1e5; end
    if r_port > 0.06, r_port = 0.06; end % Limite casing (es. 120mm diametro est)

    % --- F. OUTPUT E DIAGNOSTICA ---
    % Spinta (Thrust) = mdot_out * u_e + (Pe-Pa)Ae
    % Usiamo formula semplificata con coeff spinta Cf
    % Cf tipico ugello conico adattato ~ 1.3 - 1.5
    Thrust = Pc * A_throat * 1.45; 
    
    % Calcolo O/F
    if mdot_fuel > 0
        OF_ratio = mdot_ox / mdot_fuel;
    else
        OF_ratio = 0;
    end
    
    % Salvataggio dati
    out_Thrust(i) = Thrust;
    out_P_cc(i) = Pc / 1e5;    % Bar
    out_P_tank(i) = Ptot / 1e5;% Bar
    out_OF(i) = OF_ratio;
    out_r_port(i) = r_port * 1000; % mm
    out_mdot_ox(i) = mdot_ox;
    out_Temp(i) = T;
    out_Vu(i) = Vu;
    
    % Stop se finisce ossidante
    if ml <= 0 
        % Taglia gli array per non plottare zeri alla fine
        time = time(1:i);
        out_Thrust = out_Thrust(1:i);
        out_P_cc = out_P_cc(1:i);
        out_P_tank = out_P_tank(1:i);
        out_OF = out_OF(1:i);
        R_dot_vect=R_dot_vect(1:i);
        out_r_port = out_r_port(1:i);
        out_mdot_ox = out_mdot_ox(1:i);
        out_Temp = out_Temp(1:i);
        out_Vu = out_Vu(1:i);
        break; 
    end
end

%3. VISUALIZZAZIONE RISULTATI (GRAFICI)

figure('Name', 'Simulazione Razzo Ibrido', 'Color', 'w');

% Grafico 1: Spinta
subplot(3,2,1);
plot(time, out_Thrust, 'r', 'LineWidth', 1.5);
grid on;
title('Curva di Spinta');
xlabel('Tempo [s]'); ylabel('Spinta [N]');
yline(1000, '--k', 'Target');
xlim([0 max(time)]);

% Grafico 2: Pressioni
subplot(3,2,2);
plot(time, out_P_cc, 'b', 'LineWidth', 1.5); hold on;
plot(time, out_P_tank, 'k--', 'LineWidth', 1.5);
grid on;
title('Pressioni (Tank vs Camera)');
xlabel('Tempo [s]'); ylabel('Pressione [bar]');
legend('Camera', 'Serbatoio');
xlim([0 max(time)]);

% Grafico 3: Rapporto O/F
subplot(3,2,3);
plot(time, out_OF, 'g', 'LineWidth', 1.5);
grid on;
title('Rapporto O/F');
xlabel('Tempo [s]'); ylabel('O/F [-]');
yline(6.5, '--k', 'Ottimale');
xlim([0 max(time)]);
ylim([0 10]);

% Grafico 4: Consumo Grano (Raggio)
subplot(3,2,4);
plot(time, R_dot_vect, 'm', 'LineWidth', 1.5);
grid on;
title('Rateo di regressione (Ablazione)');
xlabel('Tempo [s]'); ylabel('Velocità [m/s]');
xlim([0 max(time)]);

subplot(3,2,5);
plot(time, out_mdot_ox, 'c', 'LineWidth', 1.5);
grid on;
title('Portata Ossidnte');
xlabel('Tempo [s]'); ylabel('Portata [kg/s]');
xlim([0 max(time)]);


subplot(3,2,6);
plot(time, out_Temp, 'y', 'LineWidth', 1.5);
grid on;
title('Temperatura Ossidante');
xlabel('Tempo [s]'); ylabel('Temperature [K]');
xlim([0 max(time)]);