function control_decisions = decisionset
% decisionset - initialize the option for the controller


decisionset.alpha = 0.5;   % in continuous time, it forces the pole to be < alpha
decisionset.theta = pi/2;  % in continuous time, it forces the poles to be inside a region
decisionset.delta = 1;       % in discrete time, it forces the poles to be inside a circle of radius delta
decisionset.gamma = 0.5;     % in discrete time, decide the center of the circle inside which the control poles are

decisionset.reduced_effort = 1; % when it is set to 1 the control effort strategy is applied
decisionset.a_l = 1e-2;         % parameter used to comute the cost  function when reduced error is introduced
decisionset.a_y = 1e1;          % another parameter for the reduced error


decisionset.Q = eye(20);        % used in H2 norm to weight the states
decisionset.R = eye(5);         % used in H2 norm to weight the inputs

decisionset.TOL = 1e-6;         % due to the fact yalmip doesn't accept strictly major conditions (>) it is used (>= TOL)

decisionset.ContStruc = 'Centralized'; % define the control structure ('Centralized', 'Decentralized', 'Bidir string', 'Bidir star')

decisionset.control_strategy = 'Standard'; % control strategy could be 'Standard' or 'H2 norm'
decisionset.plot = 'on';        % when it is set to 'on' it is possible to visualize the plot of the controlled system
decisionset.fixedmodes = 'on';  % when it is set to 'on' it is possible to see the fixed modes
decisionset.sampling_time = 1;  % the sampling time for the discrete time system
decisionset.text='off';


control_decisions = decisionset;
