1; addpath octave_shims; global P D domainNames fig mu0 Hloop_Apm mixData0 mineralNames
mu0=4*pi*1e-7; P=mineralProperties(); D=domainProperties(); domainNames={'SP','SD','PSD','MD','Hard','Para','Dia'};
mineralNames={'Magnetite';'Titanomagnetite';'Maghemite';'Hematite';'Goethite';'Greigite';'Pyrrhotite';'Paramag silicate';'Quartz/calcite'};
mixData0=[35 80 5 35 45 10 5 0 0 3;10 150 0 20 50 25 5 0 0 2;10 25 50 25 20 5 0 0 0 2;8 500 0 0 0 0 90 10 0 4;5 2000 0 0 0 0 95 5 0 2;7 120 0 25 40 25 10 0 0 3;5 500 0 20 50 20 10 0 0 2;15 5000 0 0 0 0 0 100 0 2;5 50000 0 0 0 0 0 0 100 1];
fig.UserData.instrumentRegistry.MS2.MS2B_LF_Hz=465; fig.UserData.instrumentRegistry.MS2.MS2B_HF_Hz=4650; fig.UserData.instrumentRegistry.KLY5.frequency_Hz=1220; fig.UserData.instrumentRegistry.IM1030.pulse_mT_max=2700;
Hloop_Apm=makeLoopAxis(8e5,650);
