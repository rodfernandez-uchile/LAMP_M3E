function LAMP_M3E
%LAMP_M3E  Magnetic Minerals Mixtures Explorer (M^3 E).
%
%   LAMP_M3E opens a graphical interface that predicts the results of
%   rock-magnetic experiments for a mixture of minerals, grain sizes and
%   grain shapes: susceptibility against frequency, field and temperature,
%   AMS, hysteresis, IRM and backfield, ARM, AF and thermal
%   demagnetization, M(T), the three-axis Lowrie test and a schematic FORC
%   map. It is a forward model for teaching and for planning experiments;
%   it does not fit measured data. Modules to import and use laboratory
%   data are under development; this version imports only Bartington MS2B
%   dual-frequency files.
%
%   Requires MATLAB R2023a or later. No toolboxes are needed.
%
%   Version 6.6.0 (30 December 2026)
%
%   AUTHORSHIP
%     Rodrigo A. Fernández conceived, designed and directed the project,
%     manually wrote the initial code, and tested every version. The final
%     version of the code, GUI implementation, and documentation were
%     written and cross-checked with assistance from ChatGPT and Claude.
%     Universidad de Chile
%     https://orcid.org/0000-0003-4226-6010
%
%   Code:    https://github.com/rodfernandez-uchile/LAMP_M3E
%   DOI:     https://doi.org/10.5281/zenodo.25811860 (all versions)
%   License: MIT (see LICENSE). To cite it, see CITATION.cff.
%
%   Documentation:
%     README.md                      overview and installation
%     docs/QUICK_START.md            getting started
%     docs/MODEL_IMPLEMENTATION.md   equations, sources and assumptions
%     docs/LAMP_EQUIPMENT.md         limits of the instruments and sources
%     references/REFERENCES_APA7.md  reference list
%     CHANGELOG.txt                  version history
%
%   Structure of this file:
%     1. Constants, default mixture and interface controls
%     2. Nested functions: callbacks, workspace and data import, plots
%     3. Nested functions: calculation of each experiment (model...)
%     4. Local functions: mineral library, physics helpers, smoothing
%     5. Instrument registry and Help texts

% Copyright (c) 2026 Rodrigo A. Fernández. MIT License.

clear; clc;

%% Experiment grids and constants
IR0 = instrumentRegistry();
mu0 = 4*pi*1e-7;
Hkly_Apm = linspace(IR0.KLY5.field_Apm_peak_min,IR0.KLY5.field_Apm_peak_max,360)'; % KLY-5 manual field-amplitude range
freq_Hz = logspace(log10(10),log10(10000),420)'; % includes MS2 and KLY frequencies
Hloop_Apm = makeLoopAxis(8e5,650);
BirmDefault_mT = [3 5 10 20 30 50 70 100 150 200 300 500 700 1000 1500 2000 2500 2700]';
BbackDefault_mT = -[0 10 20 30 50 70 100 150 200 300 500 700 1000 1500 2000 2500 2700]';
AFDefault_mT = [0 2 5 10 15 20 25 30 40 50 60 80 100 150 200]';
TdemagDefault_C = [20 100 150 200 250 300 325 350 400 450 500 530 560 580 610 640 675]';
Tlow_C = linspace(IR0.CSL.temperature_C_min,25,354)';          % CS-L lower limit
Thigh_C = linspace(20,700,680)';
Tmt_low_C = linspace(IR0.VFTB.temperature_C_min_electromagnet,20,320)'; % VFTB with liquid nitrogen
Tmt_high_C = linspace(20,700,500)';

%% Mineral, domain and shape defaults
mineralNames = {'Magnetite'; 'Titanomagnetite'; 'Maghemite'; 'Hematite'; 'Goethite'; ...
                'Greigite'; 'Pyrrhotite'; 'Paramag silicate'; 'Quartz/calcite'};
domainNames = {'SP','SD','PSD','MD','Hard','Para','Dia'};

% Columns: mineral %, size nm, SP %, SD %, PSD %, MD %, Hard %, Para %, Dia %, ShapeID
mixData0 = [ ...
    35    80      5  35  45  10   5    0    0   3;   % magnetite
    10   150      0  20  50  25   5    0    0   2;   % titanomagnetite
    10    25     50  25  20   5   0    0    0   2;   % maghemite
     8   500      0   0   0   0  90   10    0   4;   % hematite
     5  2000      0   0   0   0  95    5    0   2;   % goethite
     7   120      0  25  40  25  10    0    0   3;   % greigite
     5   500      0  20  50  20  10    0    0   2;   % pyrrhotite
    15  5000      0   0   0   0   0  100    0   2;   % paramagnetic silicates
     5 50000      0   0   0   0   0    0  100   1];  % quartz/calcite

P = mineralProperties();
D = domainProperties();
% Default table expressed in the Magnetic fraction % basis
mixData0Mag = convertTableBasis(mixData0,'Relative model %','Magnetic fraction %',NaN);

%% Figure and shared controls
fig = uifigure('Name','LAMP_M3E 6.6.0 - Magnetic Minerals Mixtures Explorer', ...
    'Position',initialWindowPosition(get(groot,'ScreenSize')), 'Color','w', ...
    'AutoResizeChildren','off','Scrollable','on');
fig.UserData.results = struct();
fig.UserData.version = 'v6.6.0';
fig.UserData.measuredHyst = struct('Ms_Am2kg',NaN,'Mrs_Am2kg',NaN,'Hc_mT',NaN,'Hcr_mT',NaN,'source','manual entry');
fig.UserData.appliedMixData = mixData0;
fig.UserData.editedMineralRows = false(size(mixData0,1),1);
fig.UserData.editedComponentCols = false(size(mixData0,1),7);
fig.UserData.sessionName = 'No_active_session';
fig.UserData.workspace = defaultWorkspaceState();
fig.UserData.importDraft = defaultImportDraft();
fig.UserData.activeMeasuredChiF = defaultMeasuredChiFState();
fig.UserData.selectedDatasetRow = [];
fig.UserData.mixHistory = {};
fig.UserData.historyMax = 5;
fig.UserData.savedConfigs = struct('name',{},'data',{});
fig.UserData.autoUpdate = true;
fig.UserData.instrumentRegistry = IR0;
fig.UserData.mineralLibrary = P;
fig.CloseRequestFcn = @(src,event)onAppClose();

% The left control area is tabbed so that the model
% controls remain available while workspace and measured-data controls are
% added without permanently reducing the plot area.
leftTabs = uitabgroup(fig,'AutoResizeChildren','off','Position',[15 5 470 890]);
tabModelControls = uitab(leftTabs,'Title','Model','AutoResizeChildren','off');
tabWorkspaceControls = uitab(leftTabs,'Title','Workspace','AutoResizeChildren','off');
tabDataControls = uitab(leftTabs,'Title','Data','AutoResizeChildren','off');
shared = uipanel(tabModelControls,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 465 855],'Scrollable','on');

uilabel(shared,'Text','Mineral mixture table', ...
    'Position',[18 818 220 22], 'FontWeight','bold');
uilabel(shared,'Text','Press ENTER after each number; entered values stay fixed during Normalize table. Then press Apply mixture to update the plots.', ...
    'Position',[18 770 430 44], 'WordWrap','on');

colNames = {'Mx %','size nm','SP %','SD %','PSD %','MD %','Hard %','Para %','Dia %','ShapeID'};
mixTable = uitable(shared,'Data',mixData0,'ColumnName',colNames,'RowName',mineralNames, ...
    'ColumnEditable',true(1,numel(colNames)),'Position',[15 555 440 210], ...
    'CellEditCallback',@(src,event)onMixTableEdit(event));

uilabel(shared,'Text','ShapeID: 1 equant | 2 platy | 3 elongated | 4 needle/chain', ...
    'Position',[18 528 430 22]);
uilabel(shared,'Text','Abundance basis','Position',[18 501 105 22]);
basisDD = uidropdown(shared,'Items',{'Magnetic fraction %','Relative model %','Volume %','Mass %'}, ...
    'Value','Magnetic fraction %','Position',[125 503 150 24], ...
    'Tooltip','Magnetic fraction %: rows 1-7 = relative mass % of magnetic minerals; rows 8-9 = matrix split; concentration below.', ...
    'ValueChangedFcn',@(src,event)onBasisChanged(event));
uilabel(shared,'Text','Titanomagnetite','Position',[281 501 97 22]);
tmDD = uidropdown(shared,'Items',{'TM10','TM20','TM30','TM35','TM40','TM50','TM60'}, ...
    'Value','TM35','Position',[379 503 76 24], ...
    'Tooltip',titanoSummary(0.35),'ValueChangedFcn',@(src,event)onTitanoChanged());
status = uilabel(shared,'Text','Ready','Position',[18 479 430 20],'WordWrap','on','FontSize',11);

% Mixture-related controls use a compact arrangement.
presetDD = uidropdown(shared,'Items',{'Balanced sediment','SP-rich/pedogenic', ...
    'SD/biogenic magnetite','Hard mineral rich','Paramagnetic clay rich','Iron sulfide rich', ...
    'Marine clay + biogenic','Marine silt-VF sand','Marine volcanic', ...
    'Marine granitoid','Fine glacial','Glacimarine','Hemipelagic','Pelagic + biogenic'}, ...
    'Value','Balanced sediment','Position',[18 450 190 24], ...
    'ValueChangedFcn',@(src,event)applyPreset());
uibutton(shared,'Text','Normalize table','Position',[220 450 110 24], ...
    'ButtonPushedFcn',@(src,event)normalizeTableAction());
uibutton(shared,'Text','Apply mixture','Position',[342 450 112 24], ...
    'ButtonPushedFcn',@(src,event)applyMixtureAction());
uibutton(shared,'Text','Domains from size','Position',[18 420 132 24], ...
    'ButtonPushedFcn',@(src,event)estimateDomainsFromSize());

uilabel(shared,'Text','Saved mixtures','Position',[160 422 94 22]);
savedDD = uidropdown(shared,'Items',{'(none)'},'Value','(none)', ...
    'Position',[255 420 100 24]);
uibutton(shared,'Text','Save mixture','Position',[360 420 94 24], ...
    'ButtonPushedFcn',@(src,event)saveCurrentConfig());
uibutton(shared,'Text','Load mixture','Position',[255 390 94 24], ...
    'ButtonPushedFcn',@(src,event)loadSelectedConfig());
uibutton(shared,'Text','Delete','Position',[360 390 94 24], ...
    'ButtonPushedFcn',@(src,event)deleteSelectedConfig());

% Magnetic-mineral concentration and the chi inverse helper
uilabel(shared,'Text','Magnetic minerals in the sample','Position',[18 390 230 22],'FontWeight','bold');
uilabel(shared,'Text','Conc. (mass %)','Position',[18 360 95 22]);
edConc = uieditfield(shared,'numeric','Limits',[1e-6 100],'Value',0.1, ...
    'ValueDisplayFormat','%.4g','Position',[115 362 67 22], ...
    'Tooltip','Mass % of all magnetic minerals (rows 1-7) in the whole sample.', ...
    'ValueChangedFcn',@(src,event)onConcChanged());
ckConcUnknown = uicheckbox(shared,'Text','Unknown','Value',true,'Position',[188 362 84 22], ...
    'Tooltip','Unknown: model the magnetic fraction only; absolute values per kg of magnetic minerals.', ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(shared,'Text','Rows 8-9 = matrix split','Position',[275 360 175 22],'FontSize',10);
uilabel(shared,'Text','Measured chi (m3/kg)','Position',[18 330 130 22]);
edChiMeas = uieditfield(shared,'text','Value','','Placeholder','e.g. 4.6e-7', ...
    'Position',[149 332 68 22],'Tooltip','Mass susceptibility at MS2 LF (465 Hz), m3/kg.');
uibutton(shared,'Text','Estimate conc.','Position',[221 330 100 24], ...
    'Tooltip','Solve chi = c*chi(magnetic fraction) + (1-c)*chi(matrix) for c.', ...
    'ButtonPushedFcn',@(src,event)estimateConcFromChi());
uibutton(shared,'Text','Use MS2B chi','Position',[327 330 100 24], ...
    'Tooltip','Take the LF mean of the active MS2B dataset (Data > Datasets).', ...
    'ButtonPushedFcn',@(src,event)fillChiFromMS2B());

% Mixture summary plots are shown in Tab 0.

uilabel(shared,'Text','Sample-scale anisotropy and experiment controls', ...
    'Position',[18 300 360 22], 'FontWeight','bold');
uilabel(shared,'Text','Anisotropy strength (%)','Position',[18 276 142 22]);
slAnis = uislider(shared,'Limits',[0 50],'Value',12,'Position',[173 287 265 3], ...
    'MajorTicks',0:10:50,'MinorTicks',0:2:50, ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());

uilabel(shared,'Text','Field/easy-axis angle (deg)','Position',[18 105 164 22]);
edAngle = uieditfield(shared,'numeric','Limits',[0 90],'Value',20,'Position',[184 107 55 22], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(shared,'Text','Fabric style','Position',[252 105 74 22]);   % Layout
fabricDD = uidropdown(shared,'Items',{'Mixed','Lineation-dominated','Foliation-dominated'}, ...
    'Value','Mixed','Position',[329 107 121 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());

uilabel(shared,'Text','ARM bias (uT)','Position',[18 223 99 22]);   % Layout
edBias = uieditfield(shared,'numeric','Limits',[1 IR0.LDA5PAM1.ARM_DC_uT_max],'Value',50,'Position',[120 225 55 22], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(shared,'Text','ARM AF peak (mT)','Position',[190 223 120 22]);
edArmPeak = uieditfield(shared,'numeric','Limits',[5 IR0.LDA5PAM1.AF_mT_peak_max],'Value',100,'Position',[310 225 55 22], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(shared,'Text','M(T) field (mT)','Position',[18 194 99 22]);   % Layout
edMTField = uieditfield(shared,'numeric','Limits',[1 IR0.VFTB.field_mT_max_electromagnet],'Value',400,'Position',[120 196 55 22], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
ckGoethite = uicheckbox(shared,'Text','Goethite alteration','Value',true, ...
    'Position',[190 196 160 22], 'ValueChangedFcn',@(src,event)maybeUpdateAll());

uilabel(shared,'Text','Shape model','Position',[18 164 95 22]);
shapeModelDD = uidropdown(shared,'Items',{'Ellipsoid ΔN','Heuristic'}, ...
    'Value','Ellipsoid ΔN','Position',[120 166 130 24], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(shared,'Text','ShapeID → ellipsoid ΔN','Position',[260 164 190 22],'FontSize',10);

% User-controlled Gaussian smoothing half-width applied to
% derivative spectra in Tabs 5, 7, 8, 9 and 10. Default 15 pts matches
% Behavior. Sigma follows halfWidth/3 automatically. Higher
% values smooth more (fewer peaks, broader features); lower values expose
% more structure but can amplify noise on the interpolated curve.
uilabel(shared,'Text','Smoothing (pts)','Position',[18 135 100 22]);
edSmoothHW = uieditfield(shared,'numeric','Limits',[3 40],'Value',15, ...
    'Position',[120 137 55 22], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(shared,'Text','Gaussian half-width for derivative plots (default 15).', ...
    'Position',[185 135 265 22],'FontSize',10);

ckAuto = uicheckbox(shared,'Text','Auto-update','Value',true, ...
    'Position',[18 50 100 22], 'ValueChangedFcn',@(src,event)setAutoUpdate());
uibutton(shared,'Text','Update all','Position',[124 58 82 24], ...
    'ButtonPushedFcn',@(src,event)updateAll());
uibutton(shared,'Text','Undo table','Position',[124 28 82 24], ...
    'ButtonPushedFcn',@(src,event)undoMixture());

uibutton(shared,'Text','Save scen file','Position',[214 58 110 24], ...
    'ButtonPushedFcn',@(src,event)exportScenarioFile());
uibutton(shared,'Text','Load scen file','Position',[214 28 110 24], ...
    'ButtonPushedFcn',@(src,event)loadScenarioFile());

uibutton(shared,'Text','Export active CSV','Position',[332 58 122 24], ...
    'ButtonPushedFcn',@(src,event)exportActiveCSV());
uibutton(shared,'Text','Export all','Position',[332 28 68 24], ...
    'ButtonPushedFcn',@(src,event)exportAllCSVs());
uibutton(shared,'Text','Reset','Position',[404 28 50 24], ...
    'ButtonPushedFcn',@(src,event)resetAll());

%% Workspace controls
% Workspace contains separate Context, Locations and Samples subtabs.
% Registry files remain project-level so that all sessions share a common,
% traceable sample hierarchy.
workspaceTabs = uitabgroup(tabWorkspaceControls,'AutoResizeChildren','off','Position',[0 0 465 855]);
tabWorkspaceContext = uitab(workspaceTabs,'Title','Context','AutoResizeChildren','off');
tabWorkspaceLocations = uitab(workspaceTabs,'Title','Locations','AutoResizeChildren','off');
tabWorkspaceSamples = uitab(workspaceTabs,'Title','Samples','AutoResizeChildren','off');

wsPanel = uipanel(tabWorkspaceContext,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 460 820],'Scrollable','on');
uilabel(wsPanel,'Text','LAMP workspace and session management', ...
    'Position',[18 785 420 24],'FontWeight','bold','FontSize',14);
uilabel(wsPanel,'Text', ...
    'Scientific data are stored outside the application package. Select a workspace root, then create or load a user, project and session.', ...
    'Position',[18 735 425 44],'WordWrap','on');
uilabel(wsPanel,'Text','Workspace root','Position',[18 706 105 22],'FontWeight','bold');
edWorkspaceRoot = uieditfield(wsPanel,'text','Editable','off', ...
    'Position',[18 678 425 24],'Value','No workspace selected');
uibutton(wsPanel,'Text','Select root','Position',[18 642 100 26], ...
    'ButtonPushedFcn',@(src,event)chooseWorkspaceRoot());
uibutton(wsPanel,'Text','Open root','Position',[125 642 90 26], ...
    'ButtonPushedFcn',@(src,event)openWorkspaceRoot());
uibutton(wsPanel,'Text','Refresh','Position',[222 642 85 26], ...
    'ButtonPushedFcn',@(src,event)refreshWorkspaceLists());

uilabel(wsPanel,'Text','User','Position',[18 602 90 22],'FontWeight','bold');
userDD = uidropdown(wsPanel,'Items',{'(none)'},'Value','(none)', ...
    'Position',[18 574 260 26]);
uibutton(wsPanel,'Text','New','Position',[286 574 72 26], ...
    'ButtonPushedFcn',@(src,event)newWorkspaceUser());
uibutton(wsPanel,'Text','Load','Position',[366 574 72 26], ...
    'ButtonPushedFcn',@(src,event)loadSelectedWorkspaceUser());

uilabel(wsPanel,'Text','Project','Position',[18 536 90 22],'FontWeight','bold');
projectDD = uidropdown(wsPanel,'Items',{'(none)'},'Value','(none)', ...
    'Position',[18 508 260 26]);
uibutton(wsPanel,'Text','New','Position',[286 508 72 26], ...
    'ButtonPushedFcn',@(src,event)newWorkspaceProject());
uibutton(wsPanel,'Text','Load','Position',[366 508 72 26], ...
    'ButtonPushedFcn',@(src,event)loadSelectedWorkspaceProject());

uilabel(wsPanel,'Text','Session','Position',[18 470 90 22],'FontWeight','bold');
sessionDD = uidropdown(wsPanel,'Items',{'(none)'},'Value','(none)', ...
    'Position',[18 442 260 26]);
uibutton(wsPanel,'Text','New','Position',[286 442 72 26], ...
    'ButtonPushedFcn',@(src,event)newWorkspaceSession());
uibutton(wsPanel,'Text','Load','Position',[366 442 72 26], ...
    'ButtonPushedFcn',@(src,event)loadSelectedWorkspaceSession());
uibutton(wsPanel,'Text','Close active session','Position',[286 408 152 26], ...
    'ButtonPushedFcn',@(src,event)closeActiveWorkspaceSession());

uilabel(wsPanel,'Text','Active context','Position',[18 400 110 22],'FontWeight','bold');
workspaceContextText = uitextarea(wsPanel,'Editable','off', ...
    'Position',[18 258 425 140],'FontName','Consolas','FontSize',11, ...
    'Value',{'No active workspace context.'});
workspaceStatus = uilabel(wsPanel,'Text','Select a workspace root to begin.', ...
    'Position',[18 212 425 40],'WordWrap','on','FontSize',11);

uilabel(wsPanel,'Text','Data preservation policy','Position',[18 176 220 22], ...
    'FontWeight','bold');
workspacePolicyText = uitextarea(wsPanel,'Editable','off', ...
    'Position',[18 24 425 148],'FontName','Consolas','FontSize',10, ...
    'Value',{ ...
    'raw/          Exact copies of laboratory files; never overwritten.'; ...
    'standardized/ Validated common LAMP tables.'; ...
    'derived/      Means, SD, chi_fd%, fits and other calculations.'; ...
    'registries    Locations/samples use stable IDs and update timestamps.'; ...
    'models/       Mixtures and scenario files.'; ...
    'logs/         Append-only session/import provenance.'});

%% Location registry controls
locationPanel = uipanel(tabWorkspaceLocations,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 460 820],'Scrollable','on');
uilabel(locationPanel,'Text','Project location registry', ...
    'Position',[18 785 420 24],'FontWeight','bold','FontSize',14);
locationProjectText = uilabel(locationPanel,'Text','Load a project to manage locations.', ...
    'Position',[18 754 425 26],'WordWrap','on');
uilabel(locationPanel,'Text','Location code*','Position',[18 716 105 22],'FontWeight','bold');
locCodeEdit = uieditfield(locationPanel,'text','Position',[18 688 130 26]);
uilabel(locationPanel,'Text','Location name','Position',[160 716 105 22]);
locNameEdit = uieditfield(locationPanel,'text','Position',[160 688 278 26]);
uilabel(locationPanel,'Text','Latitude','Position',[18 651 70 22]);
locLatEdit = uieditfield(locationPanel,'text','Position',[18 623 100 26]);
uilabel(locationPanel,'Text','Longitude','Position',[128 651 75 22]);
locLonEdit = uieditfield(locationPanel,'text','Position',[128 623 100 26]);
uilabel(locationPanel,'Text','Coordinate system','Position',[238 651 120 22]);
locCrsEdit = uieditfield(locationPanel,'text','Position',[238 623 200 26], ...
    'Value','WGS84');
uilabel(locationPanel,'Text','Material type','Position',[18 585 100 22]);
locMaterialDD = uidropdown(locationPanel, ...
    'Items',{'Sediment','Rock','Soil','Mixed','Other'},'Value','Sediment', ...
    'Position',[18 557 145 26]);
uilabel(locationPanel,'Text','Notes','Position',[174 585 60 22]);
locNotesEdit = uitextarea(locationPanel,'Position',[174 533 264 50]);
uibutton(locationPanel,'Text','Add / update','Position',[18 494 110 28], ...
    'ButtonPushedFcn',@(src,event)upsertLocationRecord());
uibutton(locationPanel,'Text','Clear form','Position',[136 494 94 28], ...
    'ButtonPushedFcn',@(src,event)clearLocationForm());
uibutton(locationPanel,'Text','Refresh','Position',[238 494 82 28], ...
    'ButtonPushedFcn',@(src,event)refreshLocationRegistry());
uibutton(locationPanel,'Text','Open CSV','Position',[328 494 110 28], ...
    'ButtonPushedFcn',@(src,event)openLocationRegistry());
uilabel(locationPanel,'Text','Select a table row to load it into the form. Existing codes are updated without deleting prior IDs.', ...
    'Position',[18 453 420 34],'WordWrap','on','FontSize',10);
locationTable = uitable(locationPanel,'Data',table(), ...
    'Position',[18 88 420 360],'ColumnEditable',false, ...
    'CellSelectionCallback',@(src,event)selectLocationRegistryRow(event));
locationStatus = uilabel(locationPanel,'Text','No project loaded.', ...
    'Position',[18 28 420 48],'WordWrap','on');

%% Sample, subsample and aliquot registry controls
samplePanel = uipanel(tabWorkspaceSamples,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 460 820],'Scrollable','on');
uilabel(samplePanel,'Text','Project sample / subsample / aliquot registry', ...
    'Position',[18 785 425 24],'FontWeight','bold','FontSize',14);
sampleProjectText = uilabel(samplePanel,'Text','Load a project to manage samples.', ...
    'Position',[18 754 425 26],'WordWrap','on');
uilabel(samplePanel,'Text','Location*','Position',[18 716 70 22],'FontWeight','bold');
sampleLocationDD = uidropdown(samplePanel,'Items',{'(none)'},'Value','(none)', ...
    'Position',[18 688 200 26]);
uilabel(samplePanel,'Text','Sample code*','Position',[230 716 100 22],'FontWeight','bold');
sampleCodeEdit = uieditfield(samplePanel,'text','Position',[230 688 208 26]);
uilabel(samplePanel,'Text','Subsample code','Position',[18 652 105 22]);
subsampleCodeEdit = uieditfield(samplePanel,'text','Position',[18 624 125 26]);
uilabel(samplePanel,'Text','Aliquot code','Position',[153 652 90 22]);
aliquotCodeEdit = uieditfield(samplePanel,'text','Position',[153 624 125 26]);
uilabel(samplePanel,'Text','Parent sample','Position',[288 652 100 22]);
parentSampleEdit = uieditfield(samplePanel,'text','Position',[288 624 150 26]);
uilabel(samplePanel,'Text','Core code','Position',[18 588 75 22]);
coreCodeEdit = uieditfield(samplePanel,'text','Position',[18 560 105 26]);
uilabel(samplePanel,'Text','Depth (cm)','Position',[133 588 80 22]);
depthEdit = uieditfield(samplePanel,'text','Position',[133 560 80 26]);
uilabel(samplePanel,'Text','Volume (cc)','Position',[223 588 85 22]);
volumeEdit = uieditfield(samplePanel,'text','Position',[223 560 80 26]);
uilabel(samplePanel,'Text','Weight (g)','Position',[313 588 80 22]);
weightEdit = uieditfield(samplePanel,'text','Position',[313 560 125 26]);
uilabel(samplePanel,'Text','Material','Position',[18 524 70 22]);
sampleMaterialDD = uidropdown(samplePanel, ...
    'Items',{'Sediment','Rock','Soil','Mixed','Other'},'Value','Sediment', ...
    'Position',[18 496 120 26]);
uilabel(samplePanel,'Text','Facies','Position',[148 524 55 22]);
faciesEdit = uieditfield(samplePanel,'text','Position',[148 496 130 26]);
uilabel(samplePanel,'Text','Lithology','Position',[288 524 65 22]);
lithologyEdit = uieditfield(samplePanel,'text','Position',[288 496 150 26]);
uilabel(samplePanel,'Text','Treatment state','Position',[18 460 105 22]);
treatmentDD = uidropdown(samplePanel, ...
    'Items',{'Untreated','Non-destructive measured','Remanence altered', ...
    'Heated','Chemically treated','Other'},'Value','Untreated', ...
    'Position',[18 432 180 26]);
uilabel(samplePanel,'Text','Destructive experiment','Position',[208 460 145 22]);
destructiveEdit = uieditfield(samplePanel,'text','Position',[208 432 230 26]);
availableReuseCB = uicheckbox(samplePanel,'Text','Available for reuse', ...
    'Value',true,'Position',[18 402 150 22]);
uilabel(samplePanel,'Text','Notes','Position',[178 402 45 22]);   % Layout
sampleNotesEdit = uitextarea(samplePanel,'Position',[226 382 212 42]);
uibutton(samplePanel,'Text','Add / update','Position',[18 344 110 28], ...
    'ButtonPushedFcn',@(src,event)upsertSampleRecord());
uibutton(samplePanel,'Text','Clear form','Position',[136 344 94 28], ...
    'ButtonPushedFcn',@(src,event)clearSampleForm());
uibutton(samplePanel,'Text','Refresh','Position',[238 344 82 28], ...
    'ButtonPushedFcn',@(src,event)refreshSampleRegistry());
uibutton(samplePanel,'Text','Open CSV','Position',[328 344 110 28], ...
    'ButtonPushedFcn',@(src,event)openSampleRegistry());
sampleTable = uitable(samplePanel,'Data',table(), ...
    'Position',[18 82 420 252],'ColumnEditable',false, ...
    'CellSelectionCallback',@(src,event)selectSampleRegistryRow(event));
sampleStatus = uilabel(samplePanel,'Text','No project loaded.', ...
    'Position',[18 25 420 48],'WordWrap','on');

%% Data controls and generic importer
dataTabs = uitabgroup(tabDataControls,'AutoResizeChildren','off','Position',[0 0 465 855]);
tabImportSetup = uitab(dataTabs,'Title','Import setup','AutoResizeChildren','off');
tabImportOptions = uitab(dataTabs,'Title','MS2B options','AutoResizeChildren','off');
tabDatasetRegistry = uitab(dataTabs,'Title','Datasets','AutoResizeChildren','off');

dataPanel = uipanel(tabImportSetup,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 460 820],'Scrollable','on');
uilabel(dataPanel,'Text','Generic measured-data import setup', ...
    'Position',[18 785 420 24],'FontWeight','bold','FontSize',14);
dataContextText = uitextarea(dataPanel,'Editable','off', ...
    'Position',[18 729 425 50],'FontName','Consolas','FontSize',10, ...
    'Value',{'No active session.','Create or load one in Workspace.'});
uilabel(dataPanel,'Text','Equipment','Position',[18 695 95 22],'FontWeight','bold');
equipmentDD = uidropdown(dataPanel, ...
    'Items',{'Bartington MS2B','AGICO KLY5','MAG Instruments VFTB', ...
    'AGICO LDA5/PAM1','AGICO JR6','ASC TD48-SC','ASC IM-10-30'}, ...
    'Value','Bartington MS2B','Position',[18 667 205 26], ...
    'ValueChangedFcn',@(src,event)updateExperimentDropdown());
uilabel(dataPanel,'Text','Experiment','Position',[238 695 95 22],'FontWeight','bold');
experimentDD = uidropdown(dataPanel,'Items',{'chi_frequency'}, ...
    'Value','chi_frequency','Position',[238 667 205 26], ...
    'ValueChangedFcn',@(src,event)experimentSelectionChanged());
uibutton(dataPanel,'Text','Select source','Position',[18 626 110 28], ...
    'ButtonPushedFcn',@(src,event)selectImportSourceFile());
uibutton(dataPanel,'Text','Open raw','Position',[135 626 90 28], ...
    'ButtonPushedFcn',@(src,event)openSelectedRawFolder());
uibutton(dataPanel,'Text','Clear draft','Position',[232 626 88 28], ...
    'ButtonPushedFcn',@(src,event)clearImportDraft(true));
uibutton(dataPanel,'Text','Session folder','Position',[327 626 116 28], ...
    'ButtonPushedFcn',@(src,event)openActiveSessionFolder());
sourceFileEdit = uieditfield(dataPanel,'text','Editable','off', ...
    'Position',[18 594 425 24],'Value','No source file selected');
uilabel(dataPanel,'Text','Worksheet / table','Position',[18 562 107 22]);   % Layout
sourceSheetDD = uidropdown(dataPanel,'Items',{'<none>'},'Value','<none>', ...
    'Position',[128 560 198 26], ...
    'ValueChangedFcn',@(src,event)inspectSelectedImportSheet());
uibutton(dataPanel,'Text','Inspect headers','Position',[334 560 109 26], ...
    'ButtonPushedFcn',@(src,event)inspectSelectedImportSheet());
uilabel(dataPanel,'Text','Source preview (first rows / columns)', ...
    'Position',[18 529 250 22],'FontWeight','bold');
importPreviewTable = uitable(dataPanel,'Data',table(), ...
    'Position',[18 405 425 120],'ColumnEditable',false);
uilabel(dataPanel,'Text','Proposed and user-corrected column mapping', ...
    'Position',[18 374 330 22],'FontWeight','bold');
mappingRoles = {'Location code';'Sample code';'Subsample code';'Aliquot code'; ...
    'Volume';'Weight';'Depth';'LF replicate group';'HF replicate group';'Notes'};
mappingData = [mappingRoles, repmat({'<not loaded>'},numel(mappingRoles),1), ...
    repmat({'Pending'},numel(mappingRoles),1), ...
    repmat({'<not loaded>'},numel(mappingRoles),1)];
mappingTable = uitable(dataPanel,'Data',mappingData, ...
    'ColumnName',{'Required role','Auto-detected','Confidence','User selection'}, ...
    'ColumnEditable',false(1,4), ...
    'ColumnWidth',{110 115 68 112},'Position',[18 228 425 142]);
uilabel(dataPanel,'Text','Role','Position',[18 197 34 22]);   % Layout
mappingRoleDD = uidropdown(dataPanel,'Items',mappingRoles,'Value',mappingRoles{1}, ...
    'Position',[55 195 132 26], ...
    'ValueChangedFcn',@(src,event)syncMappingEditor());
uilabel(dataPanel,'Text','Column','Position',[192 197 48 22]);   % Layout
mappingColumnDD = uidropdown(dataPanel,'Items',{'<not loaded>'}, ...
    'Value','<not loaded>','Position',[242 195 201 26]);
uibutton(dataPanel,'Text','Assign selection','Position',[18 158 155 28], ...
    'ButtonPushedFcn',@(src,event)assignMappingSelection());
uibutton(dataPanel,'Text','Select multiple','Position',[181 158 150 28], ...
    'ButtonPushedFcn',@(src,event)selectMultipleMappingColumns());
uibutton(dataPanel,'Text','Use auto','Position',[339 158 104 28], ...
    'ButtonPushedFcn',@(src,event)useAutoMappingSelection());
uibutton(dataPanel,'Text','Validate draft','Position',[18 116 95 28], ...
    'ButtonPushedFcn',@(src,event)validateImportDraft());
uibutton(dataPanel,'Text','Save profile','Position',[119 116 87 28], ...
    'ButtonPushedFcn',@(src,event)saveImportMappingProfile());
uibutton(dataPanel,'Text','Load profile','Position',[212 116 87 28], ...
    'ButtonPushedFcn',@(src,event)loadImportMappingProfile());
commitImportButton = uibutton(dataPanel,'Text','Commit MS2B import','Position',[305 116 138 28], ...
    'Enable','off','ButtonPushedFcn',@(src,event)commitImportDraft());
dataArchitectureStatus = uilabel(dataPanel, ...
    'Text','The importer can commit validated Bartington MS2B chi-frequency files and preserve raw, standardized and derived data. Modules for the other instruments are under development.', ...
    'Position',[18 28 425 76],'WordWrap','on','FontSize',11);

%% MS2B import and overlay options
importOptionsPanel = uipanel(tabImportOptions,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 460 820],'Scrollable','on');
uilabel(importOptionsPanel,'Text','Bartington MS2B chi(f) import options', ...
    'Position',[18 785 420 24],'FontWeight','bold','FontSize',14);
uilabel(importOptionsPanel,'Text', ...
    'These settings describe the imported values. The original file and values are always preserved; no silent unit conversion is applied.', ...
    'Position',[18 735 425 44],'WordWrap','on');
uilabel(importOptionsPanel,'Text','Measurement basis','Position',[18 695 130 22],'FontWeight','bold');
measurementBasisDD = uidropdown(importOptionsPanel, ...
    'Items',{'Unspecified / confirm','Bulk or volume susceptibility', ...
    'Mass-specific susceptibility','Raw instrument reading','Other'}, ...
    'Value','Unspecified / confirm','Position',[18 667 260 26]);
uilabel(importOptionsPanel,'Text','Input unit','Position',[292 695 90 22],'FontWeight','bold');
inputUnitEdit = uieditfield(importOptionsPanel,'text','Position',[292 667 146 26], ...
    'Placeholder','e.g., SI, 10^-5 SI');
pairReplicatesCB = uicheckbox(importOptionsPanel, ...
    'Text','Pair LF/HF replicates by numerical suffix when possible', ...
    'Value',true,'Position',[18 622 390 24]);
registryFallbackCB = uicheckbox(importOptionsPanel, ...
    'Text','Use project SampleRegistry metadata when source cells are blank', ...
    'Value',true,'Position',[18 588 420 24]);
allowUnregisteredCB = uicheckbox(importOptionsPanel, ...
    'Text','Allow samples absent from SampleRegistry (add a QC flag)', ...
    'Value',true,'Position',[18 554 390 24]);
uilabel(importOptionsPanel,'Text','Calculated for every imported sample', ...
    'Position',[18 510 300 22],'FontWeight','bold');
importOptionsSummary = uitextarea(importOptionsPanel,'Editable','off', ...
    'Position',[18 292 420 212],'FontName','Consolas','FontSize',10, ...
    'Value',{ ...
    'LF and HF: n, mean, sample SD and SE'; ...
    'chi_fd absolute = LFmean - HFmean'; ...
    'chi_fd% = 100*(LFmean-HFmean)/LFmean'; ...
    'paired LF-HF covariance/correlation when available'; ...
    'propagated SD and SE for chi_fd absolute and chi_fd%'; ...
    'QC: missing metadata, replicate counts, nonnumeric cells,'; ...
    '    unregistered samples, HF>LF and zero LF mean'; ...
    ''; ...
    'Plotting: imported means use SD error bars. Tab 1 scales'; ...
    'measured LF to the modeled LF value so frequency-shape'; ...
    'comparison is possible without assuming absolute calibration.'});
uilabel(importOptionsPanel,'Text','Important','Position',[18 254 90 22],'FontWeight','bold');
uilabel(importOptionsPanel,'Text', ...
    'Confirm the measurement basis and unit before formal analysis. Empty or unspecified units are retained and flagged rather than guessed.', ...
    'Position',[18 196 420 54],'WordWrap','on');
uilabel(importOptionsPanel,'Text','Raw / standardized / derived policy', ...
    'Position',[18 155 300 22],'FontWeight','bold');
uilabel(importOptionsPanel,'Text', ...
    'Raw: unchanged source copy. Standardized: one row per LF/HF replicate. Derived: one row per sample with statistics, uncertainty and QC.', ...
    'Position',[18 84 420 68],'WordWrap','on');
ms2bOptionsStatus = uilabel(importOptionsPanel,'Text','Ready for a Bartington MS2B chi_frequency draft.', ...
    'Position',[18 28 420 45],'WordWrap','on');

%% Dataset and import-profile registries
datasetPanel = uipanel(tabDatasetRegistry,'AutoResizeChildren','off','BorderType','none', ...
    'Position',[0 0 460 820],'Scrollable','on');
uilabel(datasetPanel,'Text','Session dataset registry and measured overlay', ...
    'Position',[18 785 420 24],'FontWeight','bold','FontSize',14);
datasetContextText = uitextarea(datasetPanel,'Editable','off', ...
    'Position',[18 721 425 56],'FontName','Consolas','FontSize',10, ...
    'Value',{'No active session.','Imported dataset records appear here.'});
uibutton(datasetPanel,'Text','Refresh','Position',[18 681 75 28], ...
    'ButtonPushedFcn',@(src,event)refreshDatasetRegistry());
uibutton(datasetPanel,'Text','Open registry','Position',[99 681 104 28], ...
    'ButtonPushedFcn',@(src,event)openDatasetRegistry());
uibutton(datasetPanel,'Text','Open standardized','Position',[209 681 132 28], ...
    'ButtonPushedFcn',@(src,event)openStandardizedFolder());
uibutton(datasetPanel,'Text','Open derived','Position',[347 681 96 28], ...
    'ButtonPushedFcn',@(src,event)openDerivedFolder());
uibutton(datasetPanel,'Text','Overlay selected','Position',[18 643 115 28], ...
    'ButtonPushedFcn',@(src,event)activateSelectedDatasetOverlay());
uibutton(datasetPanel,'Text','Clear overlay','Position',[138 643 96 28], ...
    'ButtonPushedFcn',@(src,event)clearMeasuredChiFOverlay());
showMeasuredCB = uicheckbox(datasetPanel,'Text','Show measured', ...
    'Value',true,'Position',[238 646 114 22],'FontSize',11, ...
    'ValueChangedFcn',@(src,event)updateAll());
showRawReplicatesCB = uicheckbox(datasetPanel,'Text','Raw replicates', ...
    'Value',false,'Position',[354 646 105 22],'FontSize',11, ...
    'ValueChangedFcn',@(src,event)updateAll());
datasetTable = uitable(datasetPanel,'Data',table(), ...
    'Position',[18 205 425 425],'ColumnEditable',false, ...
    'CellSelectionCallback',@(src,event)selectDatasetRegistryRow(event));
activeOverlayStatus = uilabel(datasetPanel, ...
    'Text','No measured dataset is active on Tab 1.', ...
    'Position',[18 161 425 36],'WordWrap','on','FontWeight','bold');
datasetStatus = uilabel(datasetPanel, ...
    'Text','One registry row is written per imported MS2B sample.', ...
    'Position',[18 98 425 56],'WordWrap','on');
uilabel(datasetPanel,'Text','Architecture note', ...
    'Position',[18 68 160 22],'FontWeight','bold');
uilabel(datasetPanel,'Text', ...
    'Select an MS2B chi_frequency registry row and activate it to overlay the measured LF/HF mean, SD and optional raw replicates on Tab 1.', ...
    'Position',[18 16 425 50],'WordWrap','on','FontSize',10);


%% Tabs
tg = uitabgroup(fig,'AutoResizeChildren','off','Position',[500 15 1145 870], ...
    'SelectionChangedFcn',@(src,event)updateActive());

tabSize  = uitab(tg,'Title','0 Grain size','AutoResizeChildren','off');
tabChi   = uitab(tg,'Title','1 chi(f)','AutoResizeChildren','off');
tabChiH  = uitab(tg,'Title','2 chi(H)','AutoResizeChildren','off');
tabAMS   = uitab(tg,'Title','3 AMS','AutoResizeChildren','off');
tabLoop  = uitab(tg,'Title','4 Hyst/Day','AutoResizeChildren','off');
tabIRM   = uitab(tg,'Title','5 IRM','AutoResizeChildren','off');
tabARM   = uitab(tg,'Title','6 ARM','AutoResizeChildren','off');
tabAF    = uitab(tg,'Title','7 AF demag','AutoResizeChildren','off');
tabTherm = uitab(tg,'Title','8 Thermal demag','AutoResizeChildren','off');
tabChiT  = uitab(tg,'Title','9 full chi(T)','AutoResizeChildren','off');
tabMT    = uitab(tg,'Title','10 VFTB M(T)','AutoResizeChildren','off');
tabLowrie = uitab(tg,'Title','11 Lowrie IRM','AutoResizeChildren','off');
tabFORC  = uitab(tg,'Title','12 FORC','AutoResizeChildren','off');
tabHelp  = uitab(tg,'Title','13 Help','AutoResizeChildren','off');


% Tab 0
uilabel(tabSize,'Text','Global size spread (%)','Position',[35 812 135 22]);
edSizeCV = uieditfield(tabSize,'numeric','Limits',[5 200],'Value',35,'Position',[172 814 55 22], ...
    'ValueChangedFcn',@(src,event)applyGlobalSpreadAndUpdate());
uilabel(tabSize,'Text','Global boundary spread (%)','Position',[240 812 170 22]);
edBoundarySpread = uieditfield(tabSize,'numeric','Limits',[5 100],'Value',20,'Position',[413 814 55 22], ...
    'ValueChangedFcn',@(src,event)applyGlobalSpreadAndUpdate());
uilabel(tabSize,'Text','Plot mode','Position',[485 812 70 22]);
grainPlotModeDD = uidropdown(tabSize,'Items',{'Weighted mixture','Individual normalized','Both','Stacked weighted'}, ...
    'Value','Both','Position',[555 814 175 24],'ValueChangedFcn',@(src,event)updateAll());
uilabel(tabSize,'Text','Size spread: distribution width | Boundary: softness of limits', ...
    'Position',[770 815 335 20],'FontSize',10, ...
    'Tooltip','Size spread sets the lognormal width; boundary spread sets the softness of the domain transitions.');
spreadTable = uitable(tabSize,'Data',repmat([35 20],numel(mineralNames),1), ...
    'ColumnName',{'Size spread %','Boundary spread %'},'RowName',mineralNames, ...
    'ColumnEditable',[true true],'Position',[770 650 335 160], ...
    'CellEditCallback',@(src,event)onSpreadTableEdit(event));

axSizeDist = uiaxes(tabSize,'Position',[35 555 700 230]);
axSizeDist.XScale = 'log';
title(axSizeDist,'Mixture grain-size distributions'); grid(axSizeDist,'on');
uilabel(tabSize,'Text','Domain plot mineral','Position',[35 505 125 22]);
grainMineralDD = uidropdown(tabSize,'Items',mineralNames,'Value',mineralNames{1}, ...
    'Position',[165 505 210 24],'ValueChangedFcn',@(src,event)updateAll());
axSizeDomain = uiaxes(tabSize,'Position',[35 280 700 210]);
axSizeDomain.XScale = 'log';
title(axSizeDomain,'Soft domain-boundary probabilities'); grid(axSizeDomain,'on');
axPie = uiaxes(tabSize,'Position',[35 35 320 205]);
title(axPie,'Minerals'); axis(axPie,'equal');
axDom = uiaxes(tabSize,'Position',[390 35 345 205]);
title(axDom,'Components'); grid(axDom,'on');
makeText(tabSize,[770 478 335 157],rightPanelText('grain'));
% Share of magnetic mass vs share of the measured signals
uilabel(tabSize,'Text','Magnetic minerals: % of mass vs % of signal', ...
    'Position',[770 452 335 22],'FontWeight','bold');
contribTable = uitable(tabSize,'Data',cell(0,5), ...
    'ColumnName',{'Mineral','Mass','chi','Ms','SIRM'},'RowName',{}, ...
    'ColumnEditable',false(1,5),'ColumnWidth',{103 56 56 56 56}, ...
    'FontSize',10,'Position',[770 258 335 192]);
resSize = makeResults(tabSize,[770 105 335 125],'Main results');
addLogo(tabSize);

% Tab 1
axChiF = uiaxes(tabChi,'Position',[35 465 700 340]);
title(axChiF,'Frequency-dependent susceptibility'); grid(axChiF,'on');
axChiBar = uiaxes(tabChi,'Position',[35 75 700 330]);
title(axChiBar,'Component contributions at MS2 LF'); grid(axChiBar,'on');
makeText(tabChi,[770 280 335 520],rightPanelText('chi'));
resChi = makeResults(tabChi,[770 105 335 125],'Main results');
addLogo(tabChi);

% Tab 2
axChiH = uiaxes(tabChiH,'Position',[35 465 700 340]);
title(axChiH,'KLY-5 susceptibility as a function of applied field'); grid(axChiH,'on');
axChiHNorm = uiaxes(tabChiH,'Position',[35 75 700 330]);
title(axChiHNorm,'Normalized chi(H) components'); grid(axChiHNorm,'on');
makeText(tabChiH,[770 280 335 520],rightPanelText('chiH'));
resChiH = makeResults(tabChiH,[770 105 335 125],'Main results');
addLogo(tabChiH);

% Tab 3
axAMS1 = uiaxes(tabAMS,'Position',[35 455 700 340]);
title(axAMS1,'Angular susceptibility response'); grid(axAMS1,'on');
axAMS2 = uiaxes(tabAMS,'Position',[35 75 700 320]);
title(axAMS2,'Principal susceptibilities and Jelinek parameters'); grid(axAMS2,'on');
makeText(tabAMS,[770 280 335 520],rightPanelText('ams'));
resAMS = makeResults(tabAMS,[770 105 335 125],'Main results');
addLogo(tabAMS);

% Tab 4
axLoop1 = uiaxes(tabLoop,'Position',[35 455 700 340]);
title(axLoop1,'Hysteresis loop and components'); grid(axLoop1,'on');
axDay = uiaxes(tabLoop,'Position',[35 75 700 320]);
title(axDay,'Day plot (slope-corrected loop; Hcr from DC demagnetization)'); grid(axDay,'on');
% Published Day-plot limits, selectable
uilabel(tabLoop,'Text','Day-plot limits','Position',[420 413 100 22]);
dayLimitsDD = uidropdown(tabLoop,'Items',{'Day et al. (1977)','Dunlop (2002)','Both'}, ...
    'Value','Day et al. (1977)','Position',[522 412 210 24], ...
    'ValueChangedFcn',@(src,event)updateActive());
makeText(tabLoop,[770 432 335 368],rightPanelText('hysteresis'));
% Model vs measured hysteresis parameters (measured column editable)
uilabel(tabLoop,'Text','Hysteresis parameters: model vs measured', ...
    'Position',[770 405 335 22],'FontWeight','bold');
hystReportTable = uitable(tabLoop,'Data',hystReportRows(nan(6,1),nan(6,1)), ...
    'ColumnName',{'Parameter','Model','Measured'},'RowName',{}, ...
    'ColumnEditable',[false false true],'ColumnWidth',{140 90 90}, ...
    'FontSize',11,'Position',[770 258 335 145], ...
    'CellEditCallback',@(src,event)measuredHystEdited(event));
resLoop = makeResults(tabLoop,[770 105 335 125],'Main results');
addLogo(tabLoop);

% Tab 5
axIRM1 = uiaxes(tabIRM,'Position',[35 455 700 340]);
title(axIRM1,'IRM acquisition and GAP derivative'); grid(axIRM1,'on');
axIRM2 = uiaxes(tabIRM,'Position',[35 75 700 320]);
title(axIRM2,'Backfield curve'); grid(axIRM2,'on');
uilabel(tabIRM,'Text','IRM steps (mT)','Position',[35 812 95 22]);
edIRMSteps = uieditfield(tabIRM,'text','Value',stepListString(BirmDefault_mT), ...
    'Position',[130 812 270 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(tabIRM,'Text','Backfield steps (mT abs)','Position',[408 812 150 22]);
edBackSteps = uieditfield(tabIRM,'text','Value',stepListString(abs(BbackDefault_mT)), ...
    'Position',[560 812 175 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());
makeText(tabIRM,[770 280 335 520],rightPanelText('irm'));
resIRM = makeResults(tabIRM,[770 105 335 125],'Main results');
addLogo(tabIRM);

% Tab 6
axARM1 = uiaxes(tabARM,'Position',[35 455 700 340]);
title(axARM1,'ARM acquisition and pARM windows'); grid(axARM1,'on');
axARM2 = uiaxes(tabARM,'Position',[35 75 700 320]);
title(axARM2,'ARM grain-size ratios'); grid(axARM2,'on');
uilabel(tabARM,'Text','ARM/pARM AF steps (mT)','Position',[35 812 160 22]);
edARMSteps = uieditfield(tabARM,'text','Value',stepListString(AFDefault_mT), ...
    'Position',[197 812 538 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());
makeText(tabARM,[770 280 335 520],rightPanelText('arm'));
resARM = makeResults(tabARM,[770 105 335 125],'Main results');
addLogo(tabARM);

% Tab 7
axAF1 = uiaxes(tabAF,'Position',[35 455 700 340]);
title(axAF1,'AF demagnetization of remanence'); grid(axAF1,'on');
axAF2 = uiaxes(tabAF,'Position',[35 75 700 320]);
title(axAF2,'Removal spectrum'); grid(axAF2,'on');
uilabel(tabAF,'Text','AF demag steps (mT)','Position',[35 812 130 22]);
edAFSteps = uieditfield(tabAF,'text','Value',stepListString(AFDefault_mT), ...
    'Position',[170 812 565 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());
makeText(tabAF,[770 280 335 520],rightPanelText('af'));
resAF = makeResults(tabAF,[770 105 335 125],'Main results');
addLogo(tabAF);

% Tab 8
axTherm1 = uiaxes(tabTherm,'Position',[35 455 700 340]);
title(axTherm1,'Thermal demagnetization of remanence'); grid(axTherm1,'on');
axTherm2 = uiaxes(tabTherm,'Position',[35 75 700 320]);
title(axTherm2,'Unblocking-temperature spectrum'); grid(axTherm2,'on');
uilabel(tabTherm,'Text','Thermal steps (deg C)','Position',[35 812 140 22]);
edThermalSteps = uieditfield(tabTherm,'text','Value',stepListString(TdemagDefault_C), ...
    'Position',[180 812 400 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());   % Layout: 420 -> 400 px
% Hold time at peak temperature per step, in minutes.
% This is the plateau time; LAMP
% TD-48 steps are 15-25 min ramp + 45-60 min plateau + 10-15 min cooling,
% and ramp/cooling add < ~1 min of effective time. Default 50 min.
% Lowering this
% raises the lab blocking temperature; raising it lowers it. The results
% box reports both the lab T50 and the geological-equivalent T50 (10^5 yr).
uilabel(tabTherm,'Text','Plateau hold (min)','Position',[585 812 112 22]);   % Layout: no overlap with steps field
edTobsThermal = uieditfield(tabTherm,'numeric','Limits',[0.1 600],'Value',50, ...
    'Position',[700 812 60 24],'ValueChangedFcn',@(src,event)maybeUpdateAll());
makeText(tabTherm,[770 280 335 520],rightPanelText('thermal'));
resTherm = makeResults(tabTherm,[770 105 335 125],'Main results');
addLogo(tabTherm);

% Tab 9
axChiT1 = uiaxes(tabChiT,'Position',[35 455 700 340]);
title(axChiT1,'Full-range Kappabridge chi(T): CS-L to CS4'); grid(axChiT1,'on');
axChiT2 = uiaxes(tabChiT,'Position',[35 75 700 320]);
title(axChiT2,'Thermal transitions and derivative'); grid(axChiT2,'on');
makeText(tabChiT,[770 280 335 520],rightPanelText('fullChiT'));
resChiT = makeResults(tabChiT,[770 105 335 125],'Main results');
addLogo(tabChiT);

% Tab 10
uilabel(tabMT,'Text','High-T steps (deg C)','Position',[35 812 126 22]);
edMTSteps = uieditfield(tabMT,'text','Value','20:25:700','Position',[163 814 170 22], ...
    'ValueChangedFcn',@(src,event)maybeUpdateAll());
uilabel(tabMT,'Text','Example: 20:25:700. Low-T part: -180 to 20 deg C (liquid N2).', ...
    'Position',[350 812 385 22]);
axMT1 = uiaxes(tabMT,'Position',[35 455 700 340]);
title(axMT1,'VFTB magnetization versus temperature'); grid(axMT1,'on');
axMT2 = uiaxes(tabMT,'Position',[35 75 700 320]);
title(axMT2,'M(T) derivative'); grid(axMT2,'on');
makeText(tabMT,[770 280 335 520],rightPanelText('mt'));
resMT = makeResults(tabMT,[770 105 335 125],'Main results');
addLogo(tabMT);

% Tab 11
uilabel(tabLowrie,'Text','Lowrie thermal steps (deg C)','Position',[35 812 174 22]);
edLowrieSteps = uieditfield(tabLowrie,'text','Value',stepListString(TdemagDefault_C), ...
    'Position',[210 812 525 24], 'ValueChangedFcn',@(src,event)maybeUpdateAll());
axLowrie1 = uiaxes(tabLowrie,'Position',[35 455 700 340]);
title(axLowrie1,'Lowrie three-axis IRM thermal demagnetization'); grid(axLowrie1,'on');
axLowrie2 = uiaxes(tabLowrie,'Position',[35 75 700 320]);
title(axLowrie2,'Soft, medium and hard coercivity fractions'); grid(axLowrie2,'on');
makeText(tabLowrie,[770 280 335 520],rightPanelText('lowrie'));
resLowrie = makeResults(tabLowrie,[770 105 335 125],'Main results');
addLogo(tabLowrie);

% Tab 12
axFORC1 = uiaxes(tabFORC,'Position',[35 120 700 650]);
title(axFORC1,'Conceptual FORC-style map'); grid(axFORC1,'on');
makeText(tabFORC,[770 280 335 520],rightPanelText('forc'));
resFORC = makeResults(tabFORC,[770 105 335 125],'Main results');
addLogo(tabFORC);

% Tab 13
tgHelp = uitabgroup(tabHelp,'AutoResizeChildren','off','Position',[15 25 1115 811]);
helpTabs(1) = uitab(tgHelp,'Title','Concepts','AutoResizeChildren','off');
helpTabs(2) = uitab(tgHelp,'Title','Minerals','AutoResizeChildren','off');
helpTabs(3) = uitab(tgHelp,'Title','Equations','AutoResizeChildren','off');
helpTabs(4) = uitab(tgHelp,'Title','Plot guide','AutoResizeChildren','off');
helpTabs(5) = uitab(tgHelp,'Title','Parameters','AutoResizeChildren','off');
helpTabs(6) = uitab(tgHelp,'Title','Equipment','AutoResizeChildren','off');
helpTabs(7) = uitab(tgHelp,'Title','Quick guide','AutoResizeChildren','off');
helpTabs(8) = uitab(tgHelp,'Title','Workflow','AutoResizeChildren','off');
helpTabs(9) = uitab(tgHelp,'Title','Data architecture','AutoResizeChildren','off');
helpTabs(10) = uitab(tgHelp,'Title','References','AutoResizeChildren','off');
helpTabs(11) = uitab(tgHelp,'Title','Version notes','AutoResizeChildren','off');
helpTabs(12) = uitab(tgHelp,'Title','Credits','AutoResizeChildren','off');
buildHelpTab(helpTabs(1),helpText('concepts'));
buildHelpTab(helpTabs(2),helpText('minerals'));
buildHelpTab(helpTabs(3),helpText('equations'));
buildHelpTab(helpTabs(4),helpText('plots'));
buildHelpTab(helpTabs(5),helpText('parameters'));
buildHelpTab(helpTabs(6),helpText('equipment'));
buildHelpTab(helpTabs(7),helpText('quickguide'));
buildHelpTab(helpTabs(8),helpText('workflow'));
buildHelpTab(helpTabs(9),helpText('dataarchitecture'));
buildHelpTab(helpTabs(10),helpText('references'));
buildHelpTab(helpTabs(11),helpText('notes'));
buildHelpTab(helpTabs(12),helpText('credits'));

%% Initial update
initializeWorkspaceUI();
styleMixtureCompatibilityCells();
% Start in the Magnetic fraction % basis
mixTable.Data = mixData0Mag;
fig.UserData.appliedMixData = mixData0Mag;
refreshBasisControls();
% Positions are scaled with the window (applyLayout)
layoutItems = recordLayout(leftTabs,recordLayout(tg));
applyLayout(layoutItems,fig.Position(3:4));
fig.SizeChangedFcn = @(src,event)applyLayout(layoutItems,fig.Position(3:4));
updateAll();

%% Nested UI callbacks
    function txt = makeText(parent,pos,lines)
        txt = uitextarea(parent,'Position',pos,'Editable','off','Value',lines,'FontName','Consolas','FontSize',13);
    end

    function txt = makeResults(parent,pos,titleText)
        uilabel(parent,'Text',titleText,'Position',[pos(1) pos(2)+pos(4)+4 pos(3) 20], ...
            'FontWeight','bold');
        txt = uitextarea(parent,'Position',pos,'Editable','off','Value',{'Waiting for update...'}, ...
            'FontName','Consolas','FontSize',12);
    end

    function addLogo(parent)
        ax = uiaxes(parent,'Position',[805 20 260 70]);
        ax.XTick = []; ax.YTick = []; ax.Box = 'off';
        axis(ax,'off');
        logoPath = fullfile(appRoot(),'assets','LAMP_logo.png');
        placeholderPath = fullfile(appRoot(),'assets','LAMP_logo_placeholder.png');
        try
            if exist(logoPath,'file')
                img = imread(logoPath);
                image(ax,img); axis(ax,'image'); axis(ax,'off');
            elseif exist(placeholderPath,'file')
                img = imread(placeholderPath);
                image(ax,img); axis(ax,'image'); axis(ax,'off');
            else
                text(ax,0.5,0.5,{'Logo not found.','Keep the folder "assets"','next to LAMP_M3E.m.'}, ...
                    'HorizontalAlignment','center','FontSize',10);
                xlim(ax,[0 1]); ylim(ax,[0 1]); axis(ax,'off');
            end
        catch
            text(ax,0.5,0.5,'The logo could not be read.','HorizontalAlignment','center','FontSize',10);
            xlim(ax,[0 1]); ylim(ax,[0 1]); axis(ax,'off');
        end
    end

    function styleMixtureCompatibilityCells()
        % Visually mark mineral/domain combinations that are not allowed by
        % the mineral parameter library. MATLAB uitable editability is
        % column-based, so invalid cell edits are still trapped/reset by the
        % table callback; this styling is a visual guide for users.
        try
            removeStyle(mixTable);
        catch
            % If removeStyle is unavailable or fails, leave existing styles.
        end
        try
            forbiddenStyle = uistyle('BackgroundColor',[0.72 0.72 0.72], ...
                'FontColor',[0.25 0.25 0.25]);
            for rr = 1:numel(P)
                allowed = logical(P(rr).allowedDomains(:))';
                for cc = 1:numel(domainNames)
                    if ~allowed(cc)
                        addStyle(mixTable,forbiddenStyle,'cell',[rr cc+2]);
                    end
                end
            end
        catch
            % Styling is non-essential; compatibility rules still enforce
            % valid mixtures during editing, Normalize table, and Apply mixture.
        end
    end


    function out = normalizeResultLines(lines)
        % Convert mixed char/string/cell/numeric result entries into a clean column cellstr.
        if ischar(lines) || isstring(lines)
            out = cellstr(string(lines(:)));
            return;
        end
        if ~iscell(lines)
            try
                out = cellstr(string(lines(:)));
            catch
                out = {char(evalc('disp(lines)'))};
            end
            return;
        end
        out = {};
        for rr = 1:numel(lines)
            item = lines{rr};
            if isempty(item)
                out{end+1,1} = ''; %#ok<AGROW>
            elseif ischar(item)
                out{end+1,1} = item; %#ok<AGROW>
            elseif isstring(item)
                tmp = cellstr(item(:));
                out = [out; tmp(:)]; %#ok<AGROW>
            elseif iscell(item)
                tmp = normalizeResultLines(item);
                out = [out; tmp(:)]; %#ok<AGROW>
            elseif isnumeric(item) || islogical(item)
                if isscalar(item)
                    out{end+1,1} = num2str(item); %#ok<AGROW>
                else
                    out{end+1,1} = mat2str(item); %#ok<AGROW>
                end
            else
                try
                    tmp = cellstr(string(item(:)));
                    out = [out; tmp(:)]; %#ok<AGROW>
                catch
                    out{end+1,1} = '<unprintable result item>'; %#ok<AGROW>
                end
            end
        end
        if isempty(out)
            out = {'No summary available.'};
        end
    end

    function setResults(txt,lines)
        if nargin < 2 || isempty(lines), lines = {'No summary available.'}; end
        lines = normalizeResultLines(lines);
        if isfield(fig.UserData,'currentWarnings')
            W = fig.UserData.currentWarnings;
            if isempty(W)
                lines = [lines; {''; 'Instrument registry: settings inside checked limits.'}]; %#ok<AGROW>
            else
                maxShow = min(4,numel(W));
                lines = [lines; {''; sprintf('Registry warnings (%d):',numel(W))}; strcat('- ',W(1:maxShow))]; %#ok<AGROW>
                if numel(W) > maxShow
                    lines = [lines; {sprintf('- ... +%d more; see RunWarnings export.',numel(W)-maxShow)}]; %#ok<AGROW>
                end
            end
        end
        txt.Value = lines;
    end

    function root = appRoot()
        root = fileparts(mfilename('fullpath'));
        if isempty(root), root = pwd; end
    end

    function txt = buildHelpTab(parent,lines)
        txt = uitextarea(parent,'Position',[20 20 1070 755], ...
            'Editable','off','Value',lines,'FontName','Consolas','FontSize',13);
    end


    function W = defaultWorkspaceState()
        W = struct('root','','userName','','userKey','','userID','', ...
            'userPath','','projectName','','projectKey','','projectID','', ...
            'projectPath','','sessionName','','sessionKey','','sessionID','', ...
            'sessionPath','','sessionStartedAt','');
        try
            if ispref('LAMP_MagneticMinerals','WorkspaceRoot')
                p = char(getpref('LAMP_MagneticMinerals','WorkspaceRoot'));
                if isfolder(p)
                    W.root = p;
                end
            end
        catch
            % Preferences are optional; the user can select a root manually.
        end
    end

    function initializeWorkspaceUI()
        W = fig.UserData.workspace;
        if isempty(W.root)
            edWorkspaceRoot.Value = 'No workspace selected';
        else
            edWorkspaceRoot.Value = W.root;
            ensureFolder(fullfile(W.root,'users'));
        end
        refreshUserDropdown('');
        refreshProjectDropdown('');
        refreshSessionDropdown('');
        refreshRegistryUI();
        refreshDatasetRegistry();
        clearImportDraft(false);
        updateExperimentDropdown();
        updateWorkspaceUI('LAMP_M3E ready. Select or create a workspace context.');
    end

    function chooseWorkspaceRoot()
        W = fig.UserData.workspace;
        startDir = W.root;
        if isempty(startDir) || ~isfolder(startDir)
            startDir = defaultWorkspaceCandidate();
        end
        p = uigetdir(startDir,'Select the external LAMP workspace root');
        if isequal(p,0)
            updateWorkspaceUI('Workspace-root selection cancelled.');
            return;
        end
        ensureFolder(p);
        ensureFolder(fullfile(p,'users'));
        try
            setpref('LAMP_MagneticMinerals','WorkspaceRoot',p);
        catch
        end
        W = defaultWorkspaceState();
        W.root = p;
        fig.UserData.workspace = W;
        edWorkspaceRoot.Value = p;
        refreshWorkspaceLists();
        updateWorkspaceUI('Workspace root selected. Create or load a user.');
    end

    function p = defaultWorkspaceCandidate()
        p = pwd;
        candidates = {getenv('USERPROFILE'),getenv('HOME'),char(userpath)};
        for ii = 1:numel(candidates)
            c = strtrim(char(candidates{ii}));
            if contains(c,pathsep)
                c = strtok(c,pathsep);
            end
            if ~isempty(c) && isfolder(c)
                docs = fullfile(c,'Documents');
                if isfolder(docs), p = docs; else, p = c; end
                return;
            end
        end
    end

    function openWorkspaceRoot()
        W = fig.UserData.workspace;
        if isempty(W.root) || ~isfolder(W.root)
            uialert(fig,'Select a valid workspace root first.','Workspace');
            return;
        end
        openFolderPath(W.root);
    end

    function refreshWorkspaceLists()
        W = fig.UserData.workspace;
        if isempty(W.root) || ~isfolder(W.root)
            refreshUserDropdown('');
            refreshProjectDropdown('');
            refreshSessionDropdown('');
            updateWorkspaceUI('No valid workspace root is selected.');
            return;
        end
        ensureFolder(fullfile(W.root,'users'));
        refreshUserDropdown(W.userKey);
        if ~isempty(W.userKey) && isfolder(W.userPath)
            refreshProjectDropdown(W.projectKey);
        else
            refreshProjectDropdown('');
        end
        if ~isempty(W.projectKey) && isfolder(W.projectPath)
            refreshSessionDropdown(W.sessionKey);
        else
            refreshSessionDropdown('');
        end
        refreshRegistryUI();
        refreshDatasetRegistry();
        updateWorkspaceUI('Workspace lists refreshed.');
    end

    function newWorkspaceUser()
        W = fig.UserData.workspace;
        if isempty(W.root) || ~isfolder(W.root)
            uialert(fig,'Select a workspace root before creating a user.','New user');
            return;
        end
        answ = inputdlg({'User display name:'},'New LAMP user',[1 55]);
        if isempty(answ), return; end
        displayName = strtrim(answ{1});
        if isempty(displayName)
            uialert(fig,'The user name cannot be empty.','New user');
            return;
        end
        base = fullfile(W.root,'users');
        key = uniqueFolderKey(base,safeFolderKey(displayName));
        userPath = fullfile(base,key);
        ensureFolder(userPath);
        ensureFolder(fullfile(userPath,'logs'));
        ensureFolder(fullfile(userPath,'projects'));
        meta = struct('entityType','user','displayName',displayName, ...
            'folderKey',key,'userID',makeEntityID('USR'), ...
            'createdAt',timestampNow(),'appVersion',fig.UserData.version);
        writeJsonFile(fullfile(userPath,'user.json'),meta);
        ensureCsvWithHeaders(fullfile(userPath,'logs','UserSessionLog.csv'), ...
            userSessionLogHeaders());
        refreshUserDropdown(key);
        loadUserByKey(key);
        updateWorkspaceUI(['Created user: ' displayName]);
    end

    function loadSelectedWorkspaceUser()
        key = selectedDropdownKey(userDD);
        if isempty(key)
            uialert(fig,'Select a user from the dropdown.','Load user');
            return;
        end
        loadUserByKey(key);
        updateWorkspaceUI(['Loaded user: ' fig.UserData.workspace.userName]);
    end

    function loadUserByKey(key)
        W = fig.UserData.workspace;
        userPath = fullfile(W.root,'users',key);
        metaPath = fullfile(userPath,'user.json');
        meta = readJsonFile(metaPath);
        W.userKey = key;
        W.userPath = userPath;
        W.userName = metadataText(meta,'displayName',key);
        W.userID = metadataText(meta,'userID',makeEntityID('USR'));
        if isempty(fieldnames(meta)) || ~isfield(meta,'userID')
            meta = struct('entityType','user','displayName',W.userName, ...
                'folderKey',key,'userID',W.userID,'createdAt',timestampNow(), ...
                'appVersion',fig.UserData.version);
            writeJsonFile(metaPath,meta);
        end
        ensureFolder(fullfile(userPath,'logs'));
        ensureFolder(fullfile(userPath,'projects'));
        ensureCsvWithHeaders(fullfile(userPath,'logs','UserSessionLog.csv'),userSessionLogHeaders());
        W.projectName = ''; W.projectKey = ''; W.projectID = ''; W.projectPath = '';
        W.sessionName = ''; W.sessionKey = ''; W.sessionID = ''; W.sessionPath = ''; W.sessionStartedAt = '';
        fig.UserData.workspace = W;
        fig.UserData.sessionName = 'No_active_session';
        fig.UserData.activeMeasuredChiF = defaultMeasuredChiFState();
        fig.UserData.selectedDatasetRow = [];
        refreshUserDropdown(key);
        refreshProjectDropdown('');
        refreshSessionDropdown('');
        refreshRegistryUI();
        refreshDatasetRegistry();
        clearImportDraft(false);
        updateWorkspaceUI('User loaded. Create or load a project.');
    end

    function newWorkspaceProject()
        W = fig.UserData.workspace;
        if isempty(W.userPath) || ~isfolder(W.userPath)
            uialert(fig,'Load a user before creating a project.','New project');
            return;
        end
        answ = inputdlg({'Project display name:'},'New LAMP project',[1 55]);
        if isempty(answ), return; end
        displayName = strtrim(answ{1});
        if isempty(displayName)
            uialert(fig,'The project name cannot be empty.','New project');
            return;
        end
        base = fullfile(W.userPath,'projects');
        key = uniqueFolderKey(base,safeFolderKey(displayName));
        projectPath = fullfile(base,key);
        ensureFolder(projectPath);
        ensureFolder(fullfile(projectPath,'sessions'));
        meta = struct('entityType','project','displayName',displayName, ...
            'folderKey',key,'projectID',makeEntityID('PRJ'), ...
            'userID',W.userID,'createdAt',timestampNow(), ...
            'appVersion',fig.UserData.version);
        writeJsonFile(fullfile(projectPath,'project.json'),meta);
        ensureProjectRegistries(projectPath);
        refreshProjectDropdown(key);
        loadProjectByKey(key);
        updateWorkspaceUI(['Created project: ' displayName]);
    end

    function loadSelectedWorkspaceProject()
        key = selectedDropdownKey(projectDD);
        if isempty(key)
            uialert(fig,'Select a project from the dropdown.','Load project');
            return;
        end
        loadProjectByKey(key);
        updateWorkspaceUI(['Loaded project: ' fig.UserData.workspace.projectName]);
    end

    function loadProjectByKey(key)
        W = fig.UserData.workspace;
        projectPath = fullfile(W.userPath,'projects',key);
        metaPath = fullfile(projectPath,'project.json');
        meta = readJsonFile(metaPath);
        W.projectKey = key;
        W.projectPath = projectPath;
        W.projectName = metadataText(meta,'displayName',key);
        W.projectID = metadataText(meta,'projectID',makeEntityID('PRJ'));
        if isempty(fieldnames(meta)) || ~isfield(meta,'projectID')
            meta = struct('entityType','project','displayName',W.projectName, ...
                'folderKey',key,'projectID',W.projectID,'userID',W.userID, ...
                'createdAt',timestampNow(),'appVersion',fig.UserData.version);
            writeJsonFile(metaPath,meta);
        end
        ensureFolder(fullfile(projectPath,'sessions'));
        ensureProjectRegistries(projectPath);
        W.sessionName = ''; W.sessionKey = ''; W.sessionID = ''; W.sessionPath = ''; W.sessionStartedAt = '';
        fig.UserData.workspace = W;
        fig.UserData.sessionName = 'No_active_session';
        refreshProjectDropdown(key);
        refreshSessionDropdown('');
        refreshRegistryUI();
        refreshDatasetRegistry();
        clearImportDraft(false);
        updateWorkspaceUI('Project loaded. Create or load a session.');
    end

    function newWorkspaceSession()
        W = fig.UserData.workspace;
        if isempty(W.projectPath) || ~isfolder(W.projectPath)
            uialert(fig,'Load a project before creating a session.','New session');
            return;
        end
        answ = inputdlg({'Session display name:'},'New LAMP session',[1 55]);
        if isempty(answ), return; end
        displayName = strtrim(answ{1});
        if isempty(displayName)
            uialert(fig,'The session name cannot be empty.','New session');
            return;
        end
        base = fullfile(W.projectPath,'sessions');
        key = uniqueFolderKey(base,safeFolderKey(displayName));
        sessionPath = fullfile(base,key);
        createSessionFolderTree(sessionPath);
        sessionID = makeEntityID('SES');
        startedAt = timestampNow();
        meta = struct('entityType','session','displayName',displayName, ...
            'folderKey',key,'sessionID',sessionID,'projectID',W.projectID, ...
            'userID',W.userID,'createdAt',startedAt,'lastOpenedAt',startedAt, ...
            'status','active','appVersionCreated',fig.UserData.version);
        writeJsonFile(fullfile(sessionPath,'session.json'),meta);
        ensureCsvWithHeaders(fullfile(sessionPath,'logs','SessionLog.csv'),sessionLogHeaders());
        ensureCsvWithHeaders(fullfile(sessionPath,'logs','ImportManifest.csv'),importManifestHeaders());
        ensureSessionDataRegistries(sessionPath);
        refreshSessionDropdown(key);
        loadSessionByKey(key,'SessionCreated');
        updateWorkspaceUI(['Created session: ' displayName]);
    end

    function loadSelectedWorkspaceSession()
        key = selectedDropdownKey(sessionDD);
        if isempty(key)
            uialert(fig,'Select a session from the dropdown.','Load session');
            return;
        end
        loadSessionByKey(key,'SessionLoaded');
        updateWorkspaceUI(['Loaded session: ' fig.UserData.workspace.sessionName]);
    end

    function loadSessionByKey(key,actionName)
        if nargin < 2, actionName = 'SessionLoaded'; end
        W = fig.UserData.workspace;
        sessionPath = fullfile(W.projectPath,'sessions',key);
        createSessionFolderTree(sessionPath);
        metaPath = fullfile(sessionPath,'session.json');
        meta = readJsonFile(metaPath);
        W.sessionKey = key;
        W.sessionPath = sessionPath;
        W.sessionName = metadataText(meta,'displayName',key);
        W.sessionID = metadataText(meta,'sessionID',makeEntityID('SES'));
        W.sessionStartedAt = timestampNow();
        if isempty(fieldnames(meta))
            meta = struct('entityType','session','displayName',W.sessionName, ...
                'folderKey',key,'sessionID',W.sessionID,'projectID',W.projectID, ...
                'userID',W.userID,'createdAt',W.sessionStartedAt, ...
                'lastOpenedAt',W.sessionStartedAt,'status','active', ...
                'appVersionCreated',fig.UserData.version);
        else
            meta.lastOpenedAt = W.sessionStartedAt;
            meta.status = 'active';
            meta.lastOpenedWithAppVersion = fig.UserData.version;
        end
        writeJsonFile(metaPath,meta);
        fig.UserData.workspace = W;
        fig.UserData.sessionName = W.sessionName;
        fig.UserData.activeMeasuredChiF = defaultMeasuredChiFState();
        fig.UserData.selectedDatasetRow = [];
        activeOverlayStatus.Text = 'No measured dataset is active on Tab 1.';
        ensureCsvWithHeaders(fullfile(sessionPath,'logs','SessionLog.csv'),sessionLogHeaders());
        ensureCsvWithHeaders(fullfile(sessionPath,'logs','ImportManifest.csv'),importManifestHeaders());
        ensureSessionDataRegistries(sessionPath);
        refreshSessionDropdown(key);
        refreshDatasetRegistry();
        clearImportDraft(false);
        appendSessionLog(actionName,'Session context activated','');
        appendUserSessionLog(actionName,'active','');
        updateWorkspaceUI('Session active. Exports and model saves now default to this session.');
        updateAll();
    end

    function closeActiveWorkspaceSession()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath)
            updateWorkspaceUI('No active session to close.');
            return;
        end
        appendSessionLog('SessionClosed','Session closed from Workspace tab','');
        appendUserSessionLog('SessionClosed','closed','');
        W.sessionName = ''; W.sessionKey = ''; W.sessionID = ''; W.sessionPath = ''; W.sessionStartedAt = '';
        fig.UserData.workspace = W;
        fig.UserData.sessionName = 'No_active_session';
        fig.UserData.activeMeasuredChiF = defaultMeasuredChiFState();
        fig.UserData.selectedDatasetRow = [];
        activeOverlayStatus.Text = 'No measured dataset is active on Tab 1.';
        refreshSessionDropdown('');
        refreshDatasetRegistry();
        clearImportDraft(false);
        updateWorkspaceUI('Active session closed; files remain preserved on disk.');
        updateAll();
    end

    function refreshUserDropdown(selectedKey)
        W = fig.UserData.workspace;
        if isempty(W.root) || ~isfolder(W.root)
            setDropdownEntities(userDD,{},{} ,'');
            return;
        end
        [items,keys] = listEntityFolders(fullfile(W.root,'users'),'user.json');
        setDropdownEntities(userDD,items,keys,selectedKey);
    end

    function refreshProjectDropdown(selectedKey)
        W = fig.UserData.workspace;
        if isempty(W.userPath) || ~isfolder(W.userPath)
            setDropdownEntities(projectDD,{},{} ,'');
            return;
        end
        [items,keys] = listEntityFolders(fullfile(W.userPath,'projects'),'project.json');
        setDropdownEntities(projectDD,items,keys,selectedKey);
    end

    function refreshSessionDropdown(selectedKey)
        W = fig.UserData.workspace;
        if isempty(W.projectPath) || ~isfolder(W.projectPath)
            setDropdownEntities(sessionDD,{},{} ,'');
            return;
        end
        [items,keys] = listEntityFolders(fullfile(W.projectPath,'sessions'),'session.json');
        setDropdownEntities(sessionDD,items,keys,selectedKey);
    end

    function [items,keys] = listEntityFolders(basePath,metaFile)
        items = {}; keys = {};
        if ~isfolder(basePath), return; end
        d = dir(basePath);
        d = d([d.isdir]);
        names = {d.name};
        keep = ~ismember(names,{'.','..'}) & ~startsWith(names,'.');
        d = d(keep);
        [~,ord] = sort(lower(string({d.name})));
        d = d(ord);
        for ii = 1:numel(d)
            key = d(ii).name;
            meta = readJsonFile(fullfile(basePath,key,metaFile));
            displayName = metadataText(meta,'displayName',key);
            items{end+1} = sprintf('%s [%s]',displayName,key); %#ok<AGROW>
            keys{end+1} = key; %#ok<AGROW>
        end
    end

    function setDropdownEntities(dd,items,keys,selectedKey)
        if isempty(items)
            dd.Items = {'(none)'};
            dd.Value = '(none)';
            dd.UserData = {''};
            return;
        end
        dd.Items = items;
        dd.UserData = keys;
        idx = find(strcmp(keys,selectedKey),1);
        if isempty(idx), idx = 1; end
        dd.Value = items{idx};
    end

    function key = selectedDropdownKey(dd)
        key = '';
        if strcmp(dd.Value,'(none)') || isempty(dd.UserData), return; end
        idx = find(strcmp(dd.Items,dd.Value),1);
        keys = dd.UserData;
        if ~isempty(idx) && idx <= numel(keys)
            key = char(keys{idx});
        end
    end

    function updateWorkspaceUI(messageText)
        if nargin < 1, messageText = ''; end
        W = fig.UserData.workspace;
        if isempty(W.root), rootText = '(none)'; else, rootText = W.root; end
        if isempty(W.userName), userText = '(none)'; else, userText = sprintf('%s | %s',W.userName,W.userID); end
        if isempty(W.projectName), projectText = '(none)'; else, projectText = sprintf('%s | %s',W.projectName,W.projectID); end
        if isempty(W.sessionName), sessionText = '(none)'; else, sessionText = sprintf('%s | %s',W.sessionName,W.sessionID); end
        edWorkspaceRoot.Value = rootText;
        workspaceContextText.Value = { ...
            ['Root:    ' rootText]; ...
            ['User:    ' userText]; ...
            ['Project: ' projectText]; ...
            ['Session: ' sessionText]};
        if isempty(messageText)
            messageText = 'Workspace context updated.';
        end
        workspaceStatus.Text = messageText;
        if isempty(W.projectName)
            locationProjectText.Text = 'Load a project to manage locations.';
            sampleProjectText.Text = 'Load a project to manage samples.';
        else
            locationProjectText.Text = sprintf('Project: %s | %s',W.projectName,W.projectID);
            sampleProjectText.Text = locationProjectText.Text;
        end
        updateDataArchitectureStatus();
    end

    function updateExperimentDropdown()
        switch equipmentDD.Value
            case 'Bartington MS2B'
                items = {'chi_frequency'};
            case 'AGICO KLY5'
                items = {'chi_frequency_1220Hz','chi_field','AMS','chi_temperature'};
            case 'MAG Instruments VFTB'
                items = {'hysteresis','IRM','backfield','FORC','magnetization_temperature'};
            case 'AGICO LDA5/PAM1'
                items = {'ARM','AF_demagnetization','pulse_magnetization'};
            case 'AGICO JR6'
                items = {'remanence_measurements'};
            case 'ASC TD48-SC'
                items = {'thermal_demagnetization','Lowrie_thermal_demagnetization'};
            case 'ASC IM-10-30'
                items = {'IRM_pulse','backfield_preparation','Lowrie_axis_IRM'};
            otherwise
                items = {'unassigned'};
        end
        experimentDD.Items = items;
        experimentDD.Value = items{1};
        experimentSelectionChanged();
    end

    function experimentSelectionChanged()
        updateDataArchitectureStatus();
        Df = fig.UserData.importDraft;
        if ~isempty(Df.sourceFile)
            inspectSelectedImportSheet();
        else
            resetMappingForContract();
        end
    end

    function updateDataArchitectureStatus()
        W = fig.UserData.workspace;
        if isempty(W.sessionName)
            dataContextText.Value = {'No active session.','Create or load one in Workspace.'};
            datasetContextText.Value = {'No active session.','Create or load one in Workspace.'};
        else
            dataContextText.Value = { ...
                ['User: ' W.userName]; ...
                ['Project: ' W.projectName]; ...
                ['Session: ' W.sessionName]};
            datasetContextText.Value = dataContextText.Value;
        end
        Df = fig.UserData.importDraft;
        if isempty(Df.sourceFile)
            draftText = 'No source file selected.';
        else
            draftText = sprintf('Draft: %s | sheet: %s',Df.sourceName,Df.sheet);
        end
        isMS2B = strcmp(equipmentDD.Value,'Bartington MS2B') && strcmp(experimentDD.Value,'chi_frequency');
        if isMS2B && ~isempty(Df.sourceFile)
            commitImportButton.Enable = 'on';
            scopeText = 'MS2B importer: validate and commit to raw/standardized/derived.';
        elseif isMS2B
            commitImportButton.Enable = 'off';
            scopeText = 'MS2B importer is ready after a source file is inspected.';
        else
            commitImportButton.Enable = 'off';
            scopeText = 'Header inspection is available; data import is not available for this experiment.';
        end
        dataArchitectureStatus.Text = sprintf('Selected: %s / %s. %s %s', ...
            equipmentDD.Value,experimentDD.Value,draftText,scopeText);
    end

    function openSelectedRawFolder()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath) || ~isfolder(W.sessionPath)
            uialert(fig,'Create or load a session before opening an experiment folder.','Data folder');
            return;
        end
        [eqFolder,expFolder] = selectedDataFolderNames();
        p = fullfile(W.sessionPath,'data','raw',eqFolder,expFolder);
        ensureFolder(p);
        openFolderPath(p);
    end

    function openActiveSessionFolder()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath) || ~isfolder(W.sessionPath)
            uialert(fig,'No active session folder is available.','Session folder');
            return;
        end
        openFolderPath(W.sessionPath);
    end

    function [eqFolder,expFolder] = selectedDataFolderNames()
        switch equipmentDD.Value
            case 'Bartington MS2B', eqFolder = 'MS2B';
            case 'AGICO KLY5', eqFolder = 'KLY5';
            case 'MAG Instruments VFTB', eqFolder = 'VFTB';
            case 'AGICO LDA5/PAM1', eqFolder = 'LDA5_PAM1';
            case 'AGICO JR6', eqFolder = 'JR6';
            case 'ASC TD48-SC', eqFolder = 'TD48_SC';
            case 'ASC IM-10-30', eqFolder = 'IM10_30';
            otherwise, eqFolder = safeFolderKey(equipmentDD.Value);
        end
        expFolder = safeFolderKey(experimentDD.Value);
    end

    function createSessionFolderTree(sessionPath)
        ensureFolder(sessionPath);
        paths = { ...
            'logs','data','data/raw','data/standardized','data/derived', ...
            'data/import_profiles','models','models/mixtures','models/scenarios', ...
            'figures','exports','notes', ...
            'data/raw/MS2B/chi_frequency', ...
            'data/raw/KLY5/chi_frequency_1220Hz','data/raw/KLY5/chi_field', ...
            'data/raw/KLY5/AMS','data/raw/KLY5/chi_temperature', ...
            'data/raw/VFTB/hysteresis','data/raw/VFTB/IRM','data/raw/VFTB/backfield', ...
            'data/raw/VFTB/FORC','data/raw/VFTB/magnetization_temperature', ...
            'data/raw/LDA5_PAM1/ARM','data/raw/LDA5_PAM1/AF_demagnetization', ...
            'data/raw/LDA5_PAM1/pulse_magnetization', ...
            'data/raw/JR6/remanence_measurements', ...
            'data/raw/TD48_SC/thermal_demagnetization', ...
            'data/raw/TD48_SC/Lowrie_thermal_demagnetization', ...
            'data/raw/IM10_30/IRM_pulse','data/raw/IM10_30/backfield_preparation', ...
            'data/raw/IM10_30/Lowrie_axis_IRM'};
        for ii = 1:numel(paths)
            ensureFolder(fullfile(sessionPath,paths{ii}));
        end
        ensureSessionDataRegistries(sessionPath);
    end

    function p = preferredSessionFolder(kind,fallbackPath)
        W = fig.UserData.workspace;
        if ~isempty(W.sessionPath) && isfolder(W.sessionPath)
            p = fullfile(W.sessionPath,kind);
            ensureFolder(p);
        else
            p = fallbackPath;
            ensureFolder(p);
        end
    end

    function T = workspaceContextTable()
        W = fig.UserData.workspace;
        T = table(string(W.root),string(W.userID),string(W.userName), ...
            string(W.projectID),string(W.projectName),string(W.sessionID), ...
            string(W.sessionName),string(W.sessionPath),string(fig.UserData.version), ...
            'VariableNames',{'WorkspaceRoot','UserID','UserName','ProjectID','ProjectName','SessionID','SessionName','SessionPath','AppVersion'});
    end

    function C = workspaceContextStruct()
        W = fig.UserData.workspace;
        C = struct('WorkspaceRoot',W.root,'UserID',W.userID,'UserName',W.userName, ...
            'ProjectID',W.projectID,'ProjectName',W.projectName, ...
            'SessionID',W.sessionID,'SessionName',W.sessionName, ...
            'SessionPath',W.sessionPath);
    end

    function appendUserSessionLog(actionName,statusName,notesText)
        W = fig.UserData.workspace;
        if isempty(W.userPath), return; end
        path = fullfile(W.userPath,'logs','UserSessionLog.csv');
        headers = userSessionLogHeaders();
        ensureCsvWithHeaders(path,headers);
        sessionEnd = '';
        if contains(lower(actionName),'closed')
            sessionEnd = timestampNow();
        end
        row = {timestampNow(),actionName,W.userID,W.userName,W.projectID,W.projectName, ...
            W.sessionID,W.sessionName,W.sessionStartedAt,sessionEnd,experimentDD.Value,'','','', ...
            fig.UserData.version,statusName,notesText};
        appendCsvRow(path,row);
    end

    function appendSessionLog(actionName,notesText,outputFile)
        W = fig.UserData.workspace;
        if isempty(W.sessionPath), return; end
        path = fullfile(W.sessionPath,'logs','SessionLog.csv');
        headers = sessionLogHeaders();
        ensureCsvWithHeaders(path,headers);
        row = {timestampNow(),actionName,W.userID,W.projectID,W.sessionID, ...
            equipmentDD.Value,experimentDD.Value,'','', '', '', '',outputFile, ...
            fig.UserData.version,notesText};
        appendCsvRow(path,row);
    end

    function H = userSessionLogHeaders()
        H = {'Timestamp','Action','UserID','UserName','ProjectID','ProjectName', ...
            'SessionID','SessionName','SessionStart','SessionEnd','Experiments', ...
            'NumberOfFiles','NumberOfSamples','Reserved','AppVersion','Status','Notes'};
    end

    function H = sessionLogHeaders()
        H = {'Timestamp','Action','UserID','ProjectID','SessionID','Equipment', ...
            'Experiment','SourceFile','DatasetID','SampleCount','ValidationStatus', ...
            'Warnings','OutputFile','AppVersion','Notes'};
    end

    function H = importManifestHeaders()
        H = {'Timestamp','FileID','OriginalFileName','OriginalPath','RawCopyPath', ...
            'FileSize_bytes','SHA256','Worksheet','ImporterVersion','Equipment', ...
            'Experiment','DetectedUnits','ColumnMappingProfile','ValidationStatus', ...
            'Warnings','StandardizedOutput','DerivedOutput'};
    end

    function Df = defaultImportDraft()
        Df = struct('sourceFile','','sourceName','','sheet','','headers',{{}}, ...
            'preview',table(),'roles',{{}},'required',[],'proposed',{{}}, ...
            'confidence',{{}},'userMapping',{{}},'validationStatus','Not inspected', ...
            'warnings',{{}},'draftID','');
    end

    function A = defaultMeasuredChiFState()
        A = struct('active',false,'datasetID','','sampleCode','','subsampleCode','', ...
            'aliquotCode','','derivedFile','','standardizedFile','', ...
            'summary',table(),'replicates',table());
    end

    function ensureProjectRegistries(projectPath)
        ensureRegistrySchema(fullfile(projectPath,'LocationRegistry.csv'),locationRegistryHeaders());
        ensureRegistrySchema(fullfile(projectPath,'SampleRegistry.csv'),sampleRegistryHeaders());
        ensureFolder(fullfile(projectPath,'registry_history'));
        ensureCsvWithHeaders(fullfile(projectPath,'registry_history','RegistryChangeLog.csv'),registryChangeLogHeaders());
        migrateProjectRegistryIDs(projectPath);
    end

    function ensureSessionDataRegistries(sessionPath)
        if isempty(sessionPath), return; end
        ensureFolder(fullfile(sessionPath,'data'));
        ensureFolder(fullfile(sessionPath,'data','import_profiles'));
        ensureRegistrySchema(fullfile(sessionPath,'data','DatasetRegistry.csv'),datasetRegistryHeaders());
        ensureRegistrySchema(fullfile(sessionPath,'data','ImportProfileRegistry.csv'),importProfileRegistryHeaders());
    end

    function H = locationRegistryHeaders()
        H = {'LocationID','LocationCode','LocationName','Latitude','Longitude', ...
            'CoordinateSystem','MaterialType','Notes','CreatedAt','ModifiedAt'};
    end

    function H = sampleRegistryHeaders()
        H = {'SampleID','LocationID','LocationCode','SampleCode','SubsampleCode', ...
            'AliquotCode','ParentSampleCode','CoreCode','Depth_cm','MaterialType', ...
            'Facies','Lithology','Volume_cc','Weight_g','TreatmentState', ...
            'DestructiveExperiment','AvailableForReuse','Notes','CreatedAt','ModifiedAt'};
    end

    function H = datasetRegistryHeaders()
        H = {'DatasetID','FileID','UserID','ProjectID','SessionID','Equipment', ...
            'Experiment','LocationCode','SampleCode','SubsampleCode','AliquotCode', ...
            'SourceFile','RawCopyPath','StandardizedFile','DerivedFile', ...
            'MeasurementBasis','InputUnit','ImportProfile','ImporterVersion', ...
            'ValidationStatus','QCFlags','ImportedAt','ModifiedAt'};
    end

    function H = importProfileRegistryHeaders()
        H = {'ProfileID','ProfileName','Equipment','Experiment','JsonPath', ...
            'CreatedAt','ModifiedAt','AppVersion'};
    end

    function H = registryChangeLogHeaders()
        H = {'Timestamp','Action','EntityType','EntityID','LocationCode', ...
            'SampleCode','SubsampleCode','AliquotCode','PreviousRecordJSON', ...
            'NewRecordJSON','UserID','ProjectID','SessionID','AppVersion'};
    end

    function migrateProjectRegistryIDs(projectPath)
        locPath = fullfile(projectPath,'LocationRegistry.csv');
        LT = readRegistryTable(locPath,locationRegistryHeaders());
        changed = false;
        nowText = timestampNow();
        for ii = 1:height(LT)
            if strlength(LT.LocationID(ii)) == 0
                LT.LocationID(ii) = string(makeEntityID('LOC'));
                changed = true;
            end
            if strlength(LT.CreatedAt(ii)) == 0
                LT.CreatedAt(ii) = string(nowText);
                changed = true;
            end
            if strlength(LT.ModifiedAt(ii)) == 0
                LT.ModifiedAt(ii) = LT.CreatedAt(ii);
                changed = true;
            end
        end
        if changed, writetable(LT,locPath); end

        samplePath = fullfile(projectPath,'SampleRegistry.csv');
        ST = readRegistryTable(samplePath,sampleRegistryHeaders());
        changed = false;
        for ii = 1:height(ST)
            if strlength(ST.SampleID(ii)) == 0
                ST.SampleID(ii) = string(makeEntityID('SMP'));
                changed = true;
            end
            if strlength(ST.LocationID(ii)) == 0 && strlength(ST.LocationCode(ii)) > 0
                j = find(strcmpi(strtrim(LT.LocationCode),strtrim(ST.LocationCode(ii))),1);
                if ~isempty(j)
                    ST.LocationID(ii) = LT.LocationID(j);
                    changed = true;
                end
            end
            if strlength(ST.CreatedAt(ii)) == 0
                ST.CreatedAt(ii) = string(nowText);
                changed = true;
            end
            if strlength(ST.ModifiedAt(ii)) == 0
                ST.ModifiedAt(ii) = ST.CreatedAt(ii);
                changed = true;
            end
        end
        if changed, writetable(ST,samplePath); end
    end

    function ensureRegistrySchema(path,headers)
        if ~isfile(path)
            ensureCsvWithHeaders(path,headers);
            return;
        end
        try
            T0 = readtable(path,'TextType','string','VariableNamingRule','preserve');
            originalHeaders = T0.Properties.VariableNames;
        catch
            originalHeaders = {};
        end
        T = readRegistryTable(path,headers);
        if ~isequal(originalHeaders,T.Properties.VariableNames)
            writetable(T,path);
        end
    end

    function T = readRegistryTable(path,headers)
        if nargin < 2, headers = {}; end
        if ~isfile(path)
            T = emptyStringTable(headers);
            return;
        end
        try
            T0 = readtable(path,'TextType','string','VariableNamingRule','preserve');
        catch
            T0 = table();
        end
        originalHeaders = T0.Properties.VariableNames;
        if isempty(headers)
            headers = originalHeaders;
        else
            headers = [headers,setdiff(originalHeaders,headers,'stable')];
        end
        T = emptyStringTable(headers);
        n = height(T0);
        if n > 0
            T = emptyStringTableWithRows(headers,n);
            for ii = 1:numel(headers)
                h = headers{ii};
                if ismember(h,originalHeaders)
                    try
                        T.(h) = string(T0.(h));
                    catch
                        T.(h) = repmat("",n,1);
                    end
                end
            end
        end
    end

    function T = emptyStringTable(headers)
        vars = cell(1,numel(headers));
        for ii = 1:numel(headers), vars{ii} = strings(0,1); end
        if isempty(headers), T = table(); else, T = table(vars{:},'VariableNames',headers); end
    end

    function T = emptyStringTableWithRows(headers,n)
        vars = cell(1,numel(headers));
        for ii = 1:numel(headers), vars{ii} = repmat("",n,1); end
        T = table(vars{:},'VariableNames',headers);
    end

    function refreshRegistryUI()
        refreshLocationRegistry();
        refreshSampleRegistry();
    end

    function refreshLocationRegistry()
        W = fig.UserData.workspace;
        if isempty(W.projectPath) || ~isfolder(W.projectPath)
            locationProjectText.Text = 'Load a project to manage locations.';
            locationTable.Data = table();
            locationStatus.Text = 'No project loaded.';
            setLocationDropdown({},{},'');
            return;
        end
        ensureProjectRegistries(W.projectPath);
        p = fullfile(W.projectPath,'LocationRegistry.csv');
        T = readRegistryTable(p,locationRegistryHeaders());
        locationTable.Data = T;
        locationProjectText.Text = sprintf('Project: %s | %s',W.projectName,W.projectID);
        locationStatus.Text = sprintf('%d location record(s). LocationCode is the editable project key; LocationID remains stable.',height(T));
        items = {}; codes = {};
        for ii = 1:height(T)
            code = char(T.LocationCode(ii));
            if isempty(strtrim(code)), continue; end
            nm = char(T.LocationName(ii));
            if isempty(strtrim(nm)), items{end+1} = code; else, items{end+1} = sprintf('%s | %s',code,nm); end %#ok<AGROW>
            codes{end+1} = code; %#ok<AGROW>
        end
        current = selectedLocationCode();
        setLocationDropdown(items,codes,current);
    end

    function setLocationDropdown(items,codes,selectedCode)
        if isempty(items)
            sampleLocationDD.Items = {'(none)'};
            sampleLocationDD.Value = '(none)';
            sampleLocationDD.UserData = {''};
            return;
        end
        sampleLocationDD.Items = items;
        sampleLocationDD.UserData = codes;
        idx = find(strcmpi(codes,selectedCode),1);
        if isempty(idx), idx = 1; end
        sampleLocationDD.Value = items{idx};
    end

    function code = selectedLocationCode()
        code = '';
        if strcmp(sampleLocationDD.Value,'(none)') || isempty(sampleLocationDD.UserData), return; end
        idx = find(strcmp(sampleLocationDD.Items,sampleLocationDD.Value),1);
        if ~isempty(idx) && idx <= numel(sampleLocationDD.UserData)
            code = char(sampleLocationDD.UserData{idx});
        end
    end

    function upsertLocationRecord()
        W = fig.UserData.workspace;
        if isempty(W.projectPath) || ~isfolder(W.projectPath)
            uialert(fig,'Load a project before adding a location.','Location registry');
            return;
        end
        code = strtrim(locCodeEdit.Value);
        if isempty(code)
            uialert(fig,'Location code is required.','Location registry');
            return;
        end
        [lat,okLat,msgLat] = optionalNumericText(locLatEdit.Value,'Latitude');
        [lon,okLon,msgLon] = optionalNumericText(locLonEdit.Value,'Longitude');
        if ~okLat || ~okLon
            uialert(fig,strjoin({msgLat,msgLon},newline),'Location registry');
            return;
        end
        p = fullfile(W.projectPath,'LocationRegistry.csv');
        H = locationRegistryHeaders();
        T = readRegistryTable(p,H);
        selectedID = '';
        if ischar(locCodeEdit.UserData) || isstring(locCodeEdit.UserData), selectedID = char(string(locCodeEdit.UserData)); end
        idx = [];
        if ~isempty(selectedID), idx = find(strcmp(T.LocationID,string(selectedID)),1); end
        if isempty(idx), idx = find(strcmpi(strtrim(T.LocationCode),code),1); end
        conflictIdx = find(strcmpi(strtrim(T.LocationCode),code));
        if ~isempty(idx), conflictIdx(conflictIdx == idx) = []; end
        if ~isempty(conflictIdx)
            uialert(fig,'Another location already uses this LocationCode.','Location registry');
            return;
        end
        oldCode = '';
        oldJson = '';
        if ~isempty(idx)
            oldCode = char(T.LocationCode(idx));
            oldJson = registryRowJson(T,idx);
        end
        nowText = timestampNow();
        isNew = isempty(idx);
        if isNew
            idx = height(T)+1;
            T(idx,:) = emptyStringTableWithRows(T.Properties.VariableNames,1);
            T.LocationID(idx) = string(makeEntityID('LOC'));
            T.CreatedAt(idx) = string(nowText);
        elseif strlength(T.LocationID(idx)) == 0
            T.LocationID(idx) = string(makeEntityID('LOC'));
        end
        T.LocationCode(idx) = string(code);
        T.LocationName(idx) = string(strtrim(locNameEdit.Value));
        T.Latitude(idx) = string(lat);
        T.Longitude(idx) = string(lon);
        T.CoordinateSystem(idx) = string(strtrim(locCrsEdit.Value));
        T.MaterialType(idx) = string(locMaterialDD.Value);
        T.Notes(idx) = string(textAreaToText(locNotesEdit));
        T.ModifiedAt(idx) = string(nowText);
        writetable(T,p);
        locationID = char(T.LocationID(idx));
        if ~isNew && ~strcmp(oldCode,code)
            samplePath = fullfile(W.projectPath,'SampleRegistry.csv');
            ST = readRegistryTable(samplePath,sampleRegistryHeaders());
            hit = strcmp(ST.LocationID,string(locationID)) | strcmpi(strtrim(ST.LocationCode),oldCode);
            if any(hit)
                ST.LocationCode(hit) = string(code);
                ST.LocationID(hit) = string(locationID);
                ST.ModifiedAt(hit) = string(nowText);
                writetable(ST,samplePath);
            end
        end
        newJson = registryRowJson(T,idx);
        if isNew, action = 'LocationCreated'; else, action = 'LocationUpdated'; end
        appendRegistryChangeLog(action,'Location',locationID,code,'','','',oldJson,newJson);
        refreshLocationRegistry();
        setLocationDropdownSelection(code);
        locCodeEdit.UserData = locationID;
        refreshSampleRegistry();
        appendSessionLog(action,['LocationCode=' code],p);
        locationStatus.Text = sprintf('%s: %s',action,code);
    end

    function selectLocationRegistryRow(event)
        if isempty(event.Indices), return; end
        r = event.Indices(1,1);
        T = locationTable.Data;
        if ~istable(T) || r > height(T), return; end
        locCodeEdit.UserData = char(T.LocationID(r));
        locCodeEdit.Value = char(T.LocationCode(r));
        locNameEdit.Value = char(T.LocationName(r));
        locLatEdit.Value = char(T.Latitude(r));
        locLonEdit.Value = char(T.Longitude(r));
        locCrsEdit.Value = char(T.CoordinateSystem(r));
        setDropdownValueIfPresent(locMaterialDD,char(T.MaterialType(r)));
        setTextAreaFromText(locNotesEdit,char(T.Notes(r)));
        locationStatus.Text = sprintf('Loaded location row %d for review or update.',r);
    end

    function clearLocationForm()
        locCodeEdit.UserData = '';
        locCodeEdit.Value = '';
        locNameEdit.Value = '';
        locLatEdit.Value = '';
        locLonEdit.Value = '';
        locCrsEdit.Value = 'WGS84';
        locMaterialDD.Value = 'Sediment';
        locNotesEdit.Value = {''};
        locationStatus.Text = 'Location form cleared.';
    end

    function openLocationRegistry()
        W = fig.UserData.workspace;
        if isempty(W.projectPath), uialert(fig,'Load a project first.','Location registry'); return; end
        p = fullfile(W.projectPath,'LocationRegistry.csv');
        ensureProjectRegistries(W.projectPath);
        openFilePath(p);
    end

    function refreshSampleRegistry()
        W = fig.UserData.workspace;
        if isempty(W.projectPath) || ~isfolder(W.projectPath)
            sampleProjectText.Text = 'Load a project to manage samples.';
            sampleTable.Data = table();
            sampleStatus.Text = 'No project loaded.';
            return;
        end
        ensureProjectRegistries(W.projectPath);
        p = fullfile(W.projectPath,'SampleRegistry.csv');
        T = readRegistryTable(p,sampleRegistryHeaders());
        sampleTable.Data = T;
        sampleProjectText.Text = sprintf('Project: %s | %s',W.projectName,W.projectID);
        sampleStatus.Text = sprintf('%d sample/subsample/aliquot record(s). Composite code fields identify each physical item.',height(T));
    end

    function upsertSampleRecord()
        W = fig.UserData.workspace;
        if isempty(W.projectPath) || ~isfolder(W.projectPath)
            uialert(fig,'Load a project before adding a sample.','Sample registry');
            return;
        end
        locationCode = selectedLocationCode();
        sampleCode = strtrim(sampleCodeEdit.Value);
        if isempty(locationCode) || isempty(sampleCode)
            uialert(fig,'Location and Sample code are required.','Sample registry');
            return;
        end
        fields = {depthEdit.Value,'Depth (cm)';volumeEdit.Value,'Volume (cc)';weightEdit.Value,'Weight (g)'};
        parsed = cell(1,3);
        errors = {};
        for jj = 1:3
            [parsed{jj},ok,msg] = optionalNumericText(fields{jj,1},fields{jj,2});
            if ~ok, errors{end+1} = msg; end %#ok<AGROW>
        end
        if ~isempty(errors)
            uialert(fig,strjoin(errors,newline),'Sample registry');
            return;
        end
        locT = readRegistryTable(fullfile(W.projectPath,'LocationRegistry.csv'),locationRegistryHeaders());
        locIdx = find(strcmpi(strtrim(locT.LocationCode),locationCode),1);
        if isempty(locIdx)
            uialert(fig,'The selected location is no longer present in LocationRegistry.csv. Refresh the registry.','Sample registry');
            return;
        end
        locationID = char(locT.LocationID(locIdx));
        p = fullfile(W.projectPath,'SampleRegistry.csv');
        H = sampleRegistryHeaders();
        T = readRegistryTable(p,H);
        subsampleCode = strtrim(subsampleCodeEdit.Value);
        aliquotCode = strtrim(aliquotCodeEdit.Value);
        selectedID = '';
        if ischar(sampleCodeEdit.UserData) || isstring(sampleCodeEdit.UserData), selectedID = char(string(sampleCodeEdit.UserData)); end
        idx = [];
        if ~isempty(selectedID), idx = find(strcmp(T.SampleID,string(selectedID)),1); end
        keyHit = strcmpi(strtrim(T.LocationCode),locationCode) & ...
            strcmpi(strtrim(T.SampleCode),sampleCode) & ...
            strcmpi(strtrim(T.SubsampleCode),subsampleCode) & ...
            strcmpi(strtrim(T.AliquotCode),aliquotCode);
        conflictIdx = find(keyHit);
        if ~isempty(idx), conflictIdx(conflictIdx == idx) = []; end
        if ~isempty(conflictIdx)
            uialert(fig,'Another registry row already uses this location/sample/subsample/aliquot combination.','Sample registry');
            return;
        end
        if isempty(idx), idx = find(keyHit,1); end
        oldJson = '';
        if ~isempty(idx), oldJson = registryRowJson(T,idx); end
        nowText = timestampNow();
        isNew = isempty(idx);
        if isNew
            idx = height(T)+1;
            T(idx,:) = emptyStringTableWithRows(T.Properties.VariableNames,1);
            T.SampleID(idx) = string(makeEntityID('SMP'));
            T.CreatedAt(idx) = string(nowText);
        elseif strlength(T.SampleID(idx)) == 0
            T.SampleID(idx) = string(makeEntityID('SMP'));
        end
        T.LocationID(idx) = string(locationID);
        T.LocationCode(idx) = string(locationCode);
        T.SampleCode(idx) = string(sampleCode);
        T.SubsampleCode(idx) = string(subsampleCode);
        T.AliquotCode(idx) = string(aliquotCode);
        T.ParentSampleCode(idx) = string(strtrim(parentSampleEdit.Value));
        T.CoreCode(idx) = string(strtrim(coreCodeEdit.Value));
        T.Depth_cm(idx) = string(parsed{1});
        T.MaterialType(idx) = string(sampleMaterialDD.Value);
        T.Facies(idx) = string(strtrim(faciesEdit.Value));
        T.Lithology(idx) = string(strtrim(lithologyEdit.Value));
        T.Volume_cc(idx) = string(parsed{2});
        T.Weight_g(idx) = string(parsed{3});
        T.TreatmentState(idx) = string(treatmentDD.Value);
        T.DestructiveExperiment(idx) = string(strtrim(destructiveEdit.Value));
        T.AvailableForReuse(idx) = string(logicalText(availableReuseCB.Value));
        T.Notes(idx) = string(textAreaToText(sampleNotesEdit));
        T.ModifiedAt(idx) = string(nowText);
        writetable(T,p);
        sampleID = char(T.SampleID(idx));
        newJson = registryRowJson(T,idx);
        if isNew, action = 'SampleCreated'; else, action = 'SampleUpdated'; end
        appendRegistryChangeLog(action,'Sample',sampleID,locationCode,sampleCode,subsampleCode,aliquotCode,oldJson,newJson);
        refreshSampleRegistry();
        sampleCodeEdit.UserData = sampleID;
        appendSessionLog(action,sprintf('Sample=%s; Subsample=%s; Aliquot=%s',sampleCode,subsampleCode,aliquotCode),p);
        sampleStatus.Text = sprintf('%s: %s / %s / %s',action,sampleCode,subsampleCode,aliquotCode);
    end

    function selectSampleRegistryRow(event)
        if isempty(event.Indices), return; end
        r = event.Indices(1,1);
        T = sampleTable.Data;
        if ~istable(T) || r > height(T), return; end
        setLocationDropdownSelection(char(T.LocationCode(r)));
        sampleCodeEdit.UserData = char(T.SampleID(r));
        sampleCodeEdit.Value = char(T.SampleCode(r));
        subsampleCodeEdit.Value = char(T.SubsampleCode(r));
        aliquotCodeEdit.Value = char(T.AliquotCode(r));
        parentSampleEdit.Value = char(T.ParentSampleCode(r));
        coreCodeEdit.Value = char(T.CoreCode(r));
        depthEdit.Value = char(T.Depth_cm(r));
        setDropdownValueIfPresent(sampleMaterialDD,char(T.MaterialType(r)));
        faciesEdit.Value = char(T.Facies(r));
        lithologyEdit.Value = char(T.Lithology(r));
        volumeEdit.Value = char(T.Volume_cc(r));
        weightEdit.Value = char(T.Weight_g(r));
        setDropdownValueIfPresent(treatmentDD,char(T.TreatmentState(r)));
        destructiveEdit.Value = char(T.DestructiveExperiment(r));
        availableReuseCB.Value = any(strcmpi(char(T.AvailableForReuse(r)),{'true','1','yes'}));
        setTextAreaFromText(sampleNotesEdit,char(T.Notes(r)));
        sampleStatus.Text = sprintf('Loaded sample row %d for review or update.',r);
    end

    function setLocationDropdownSelection(code)
        codes = sampleLocationDD.UserData;
        idx = find(strcmpi(codes,code),1);
        if ~isempty(idx), sampleLocationDD.Value = sampleLocationDD.Items{idx}; end
    end

    function clearSampleForm()
        sampleCodeEdit.UserData = '';
        sampleCodeEdit.Value = '';
        subsampleCodeEdit.Value = '';
        aliquotCodeEdit.Value = '';
        parentSampleEdit.Value = '';
        coreCodeEdit.Value = '';
        depthEdit.Value = '';
        volumeEdit.Value = '';
        weightEdit.Value = '';
        sampleMaterialDD.Value = 'Sediment';
        faciesEdit.Value = '';
        lithologyEdit.Value = '';
        treatmentDD.Value = 'Untreated';
        destructiveEdit.Value = '';
        availableReuseCB.Value = true;
        sampleNotesEdit.Value = {''};
        sampleStatus.Text = 'Sample form cleared.';
    end

    function openSampleRegistry()
        W = fig.UserData.workspace;
        if isempty(W.projectPath), uialert(fig,'Load a project first.','Sample registry'); return; end
        p = fullfile(W.projectPath,'SampleRegistry.csv');
        ensureProjectRegistries(W.projectPath);
        openFilePath(p);
    end

    function appendRegistryChangeLog(actionName,entityType,entityID,locationCode,sampleCode,subsampleCode,aliquotCode,oldJson,newJson)
        W = fig.UserData.workspace;
        if isempty(W.projectPath), return; end
        p = fullfile(W.projectPath,'registry_history','RegistryChangeLog.csv');
        ensureCsvWithHeaders(p,registryChangeLogHeaders());
        appendCsvRow(p,{timestampNow(),actionName,entityType,entityID,locationCode, ...
            sampleCode,subsampleCode,aliquotCode,oldJson,newJson,W.userID, ...
            W.projectID,W.sessionID,fig.UserData.version});
    end

    function txt = registryRowJson(T,rowIndex)
        txt = '';
        if isempty(rowIndex) || rowIndex < 1 || rowIndex > height(T), return; end
        try
            txt = jsonencode(table2struct(T(rowIndex,:)));
        catch
            txt = '';
        end
    end

    function [txt,ok,msg] = optionalNumericText(raw,labelText)
        txt = strtrim(char(string(raw)));
        ok = true; msg = '';
        if isempty(txt), return; end
        value = str2double(strrep(txt,',','.'));
        if ~isfinite(value)
            ok = false;
            msg = sprintf('%s must be numeric or blank.',labelText);
            return;
        end
        txt = sprintf('%.15g',value);
    end

    function txt = logicalText(v)
        if v, txt = 'true'; else, txt = 'false'; end
    end

    function txt = textAreaToText(h)
        v = h.Value;
        if ischar(v), txt = v; else, txt = strjoin(cellstr(string(v)),newline); end
    end

    function setTextAreaFromText(h,txt)
        if isempty(txt), h.Value = {''}; else, h.Value = cellstr(splitlines(string(txt))); end
    end

    function setDropdownValueIfPresent(dd,valueText)
        idx = find(strcmpi(dd.Items,valueText),1);
        if ~isempty(idx), dd.Value = dd.Items{idx}; end
    end

    function selectImportSourceFile()
        W = fig.UserData.workspace;
        startDir = pwd;
        if ~isempty(W.sessionPath), startDir = fullfile(W.sessionPath,'data','raw'); end
        [file,path] = uigetfile({'*.csv;*.xlsx;*.xls;*.txt','Supported data files (*.csv, *.xlsx, *.xls, *.txt)'; ...
            '*.*','All files'},'Select laboratory data file',startDir);
        if isequal(file,0), return; end
        Df = defaultImportDraft();
        Df.sourceFile = fullfile(path,file);
        Df.sourceName = file;
        Df.draftID = makeEntityID('DRF');
        fig.UserData.importDraft = Df;
        sourceFileEdit.Value = Df.sourceFile;
        sheets = importSheetNames(Df.sourceFile);
        if isempty(sheets), sheets = {'<default>'}; end
        sourceSheetDD.Items = sheets;
        sourceSheetDD.Value = sheets{1};
        inspectSelectedImportSheet();
    end

    function sheets = importSheetNames(filePath)
        [~,~,ext] = fileparts(filePath);
        if any(strcmpi(ext,{'.xlsx','.xls','.xlsm'}))
            try
                sheets = cellstr(sheetnames(filePath));
            catch
                try
                    [~,sheets] = xlsfinfo(filePath);
                catch
                    sheets = {};
                end
            end
        else
            sheets = {'<default>'};
        end
    end

    function inspectSelectedImportSheet()
        Df = fig.UserData.importDraft;
        if isempty(Df.sourceFile) || ~isfile(Df.sourceFile), return; end
        sheetValue = sourceSheetDD.Value;
        try
            T = readSourceTablePreserveHeaders(Df.sourceFile,sheetValue);
        catch ME
            importPreviewTable.Data = table();
            dataArchitectureStatus.Text = ['Could not inspect source file: ' ME.message];
            return;
        end
        Df.sheet = sheetValue;
        Df.headers = T.Properties.VariableNames;
        nRows = min(height(T),8);
        nCols = min(width(T),12);
        if nRows > 0 && nCols > 0
            Df.preview = T(1:nRows,1:nCols);
            importPreviewTable.Data = Df.preview;
        else
            Df.preview = table();
            importPreviewTable.Data = table();
        end
        [roles,required,aliases,groups] = importerContract(equipmentDD.Value,experimentDD.Value);
        [proposed,confidence] = autoDetectImportMappings(Df.headers,roles,aliases,groups);
        Df.roles = roles;
        Df.required = required;
        Df.proposed = proposed;
        Df.confidence = confidence;
        Df.userMapping = proposed;
        Df.validationStatus = 'Inspected';
        Df.warnings = {};
        fig.UserData.importDraft = Df;
        updateMappingTable();
        updateDataArchitectureStatus();
    end

    function T = readSourceTablePreserveHeaders(filePath,sheetValue)
        [~,~,ext] = fileparts(filePath);
        if any(strcmpi(ext,{'.xlsx','.xls','.xlsm'})) && ~strcmp(sheetValue,'<default>')
            opts = detectImportOptions(filePath,'Sheet',sheetValue,'VariableNamingRule','preserve');
            T = readtable(filePath,opts);
        else
            opts = detectImportOptions(filePath,'VariableNamingRule','preserve');
            T = readtable(filePath,opts);
        end
    end

    function resetMappingForContract()
        [roles,required,~,~] = importerContract(equipmentDD.Value,experimentDD.Value);
        Df = fig.UserData.importDraft;
        Df.roles = roles;
        Df.required = required;
        Df.proposed = repmat({'<not loaded>'},numel(roles),1);
        Df.confidence = repmat({'Pending'},numel(roles),1);
        Df.userMapping = Df.proposed;
        fig.UserData.importDraft = Df;
        updateMappingTable();
    end

    function [roles,required,aliases,groups] = importerContract(equipmentName,experimentName)
        baseRoles = {'Location code','Sample code','Subsample code','Aliquot code'};
        baseReq = [false true false false];
        baseAliases = { ...
            {'location','locationcode','site','sitecode','station','stationcode'}; ...
            {'sample','samplecode','sampleid','specimen','specimencode'}; ...
            {'subsample','subsamplecode','subsampleid'}; ...
            {'aliquot','aliquotcode','aliquotid'} };
        baseGroups = [false false false false];
        switch experimentName
            case 'chi_frequency'
                roles = [baseRoles,{'Volume','Weight','Depth','LF replicate group','HF replicate group','Notes'}];
                required = [baseReq false false false true true false];
                aliases = [baseAliases; ...
                    {{'volume','volumecc','volcc','samplevolume'}}; ...
                    {{'weight','weightg','mass','massg','sampleweight'}}; ...
                    {{'depth','depthcm','coredepth'}}; ...
                    {{'lf','lowfrequency','lfbulk','lowfreq'}}; ...
                    {{'hf','highfrequency','hfbulk','highfreq'}}; ...
                    {{'notes','note','comments','comment','remarks'}}];
                groups = [baseGroups false false false true true false];
            case {'chi_field'}
                roles = [baseRoles,{'Applied field','Susceptibility'}];
                required = [baseReq true true];
                aliases = [baseAliases;{{'field','appliedfield','hmta1','bmt'}};{{'susceptibility','chi','kappa'}}];
                groups = [baseGroups false false];
            case {'hysteresis'}
                roles = [baseRoles,{'Applied field','Magnetization'}];
                required = [baseReq true true];
                aliases = [baseAliases;{{'field','appliedfield','b','h'}};{{'magnetization','moment','m'}}];
                groups = [baseGroups false false];
            case {'IRM','IRM_pulse'}
                roles = [baseRoles,{'Applied field','Remanence'}];
                required = [baseReq true true];
                aliases = [baseAliases;{{'field','appliedfield','pulsefield'}};{{'remanence','irm','moment','intensity'}}];
                groups = [baseGroups false false];
            case {'backfield','backfield_preparation'}
                roles = [baseRoles,{'Reverse field','Remanence'}];
                required = [baseReq true true];
                aliases = [baseAliases;{{'reversefield','backfield','field'}};{{'remanence','moment','intensity'}}];
                groups = [baseGroups false false];
            case {'magnetization_temperature'}
                roles = [baseRoles,{'Temperature','Magnetization','Branch'}];
                required = [baseReq true true false];
                aliases = [baseAliases;{{'temperature','tempc','tempk'}};{{'magnetization','moment','m'}};{{'branch','heatingcooling','segment'}}];
                groups = [baseGroups false false false];
            case {'chi_temperature'}
                roles = [baseRoles,{'Temperature','Susceptibility','Branch'}];
                required = [baseReq true true false];
                aliases = [baseAliases;{{'temperature','tempc','tempk'}};{{'susceptibility','chi','kappa'}};{{'branch','heatingcooling','segment'}}];
                groups = [baseGroups false false false];
            case {'AF_demagnetization'}
                roles = [baseRoles,{'AF step','Moment / intensity'}];
                required = [baseReq true true];
                aliases = [baseAliases;{{'afstep','afmt','fieldmt','step'}};{{'moment','intensity','remanence','m'}}];
                groups = [baseGroups false false];
            case {'thermal_demagnetization','Lowrie_thermal_demagnetization'}
                roles = [baseRoles,{'Temperature step','Moment / intensity'}];
                required = [baseReq true true];
                aliases = [baseAliases;{{'temperature','temperaturestep','tempc','step'}};{{'moment','intensity','remanence','m'}}];
                groups = [baseGroups false false];
            otherwise
                roles = [baseRoles,{'Independent variable','Measured value','Unit'}];
                required = [baseReq true true false];
                aliases = [baseAliases;{{'step','field','temperature','frequency','x'}};{{'value','measurement','moment','susceptibility','y'}};{{'unit','units'}}];
                groups = [baseGroups false false false];
        end
        %#ok<NASGU> equipmentName is retained in the contract signature for future equipment-specific aliases.
    end

    function [proposed,confidence] = autoDetectImportMappings(headers,roles,aliases,groups)
        proposed = cell(numel(roles),1);
        confidence = cell(numel(roles),1);
        normHeaders = cellfun(@normalizeHeaderToken,headers,'UniformOutput',false);
        for ii = 1:numel(roles)
            aliasList = aliases{ii};
            normAliases = cellfun(@normalizeHeaderToken,aliasList,'UniformOutput',false);
            if groups(ii)
                idx = [];
                for jj = 1:numel(normHeaders)
                    if any(cellfun(@(a) contains(normHeaders{jj},a),normAliases))
                        idx(end+1) = jj; %#ok<AGROW>
                    end
                end
                if isempty(idx)
                    proposed{ii} = '<not detected>';
                    confidence{ii} = 'None';
                else
                    proposed{ii} = strjoin(headers(idx),'; ');
                    confidence{ii} = 'High';
                end
            else
                exact = find(ismember(normHeaders,normAliases),1);
                if ~isempty(exact)
                    proposed{ii} = headers{exact};
                    confidence{ii} = 'High';
                else
                    hit = [];
                    for jj = 1:numel(normHeaders)
                        if any(cellfun(@(a) contains(normHeaders{jj},a) || contains(a,normHeaders{jj}),normAliases))
                            hit = jj; break;
                        end
                    end
                    if isempty(hit)
                        proposed{ii} = '<not detected>';
                        confidence{ii} = 'None';
                    else
                        proposed{ii} = headers{hit};
                        confidence{ii} = 'Medium';
                    end
                end
            end
        end
    end

    function token = normalizeHeaderToken(raw)
        token = lower(regexprep(char(string(raw)),'[^a-zA-Z0-9]+',''));
    end

    function updateMappingTable()
        Df = fig.UserData.importDraft;
        if isempty(Df.roles)
            mappingTable.Data = cell(0,4);
            mappingRoleDD.Items = {'<none>'};
            mappingRoleDD.Value = '<none>';
            mappingColumnDD.Items = {'<not loaded>'};
            mappingColumnDD.Value = '<not loaded>';
            return;
        end
        requiredText = cell(numel(Df.roles),1);
        for ii = 1:numel(Df.roles)
            if Df.required(ii), requiredText{ii} = [Df.roles{ii} ' *']; else, requiredText{ii} = Df.roles{ii}; end
        end
        mappingTable.Data = [requiredText(:),Df.proposed(:),Df.confidence(:),Df.userMapping(:)];
        mappingRoleDD.Items = Df.roles;
        if ~ismember(mappingRoleDD.Value,Df.roles), mappingRoleDD.Value = Df.roles{1}; end
        choices = [{'<Use auto-detected>','<Not present>','<Ignore>'},Df.headers(:)'];
        choices = unique(choices,'stable');
        mappingColumnDD.Items = choices;
        syncMappingEditor();
    end

    function syncMappingEditor()
        Df = fig.UserData.importDraft;
        if isempty(Df.roles) || strcmp(mappingRoleDD.Value,'<none>'), return; end
        idx = find(strcmp(Df.roles,mappingRoleDD.Value),1);
        if isempty(idx), return; end
        current = Df.userMapping{idx};
        if ismember(current,mappingColumnDD.Items)
            mappingColumnDD.Value = current;
        else
            mappingColumnDD.Value = '<Use auto-detected>';
        end
    end

    function assignMappingSelection()
        Df = fig.UserData.importDraft;
        if isempty(Df.roles), return; end
        idx = find(strcmp(Df.roles,mappingRoleDD.Value),1);
        if isempty(idx), return; end
        choice = mappingColumnDD.Value;
        if strcmp(choice,'<Use auto-detected>'), choice = Df.proposed{idx}; end
        Df.userMapping{idx} = choice;
        Df.validationStatus = 'Mapping edited';
        fig.UserData.importDraft = Df;
        updateMappingTable();
        updateDataArchitectureStatus();
    end

    function useAutoMappingSelection()
        Df = fig.UserData.importDraft;
        if isempty(Df.roles), return; end
        idx = find(strcmp(Df.roles,mappingRoleDD.Value),1);
        if isempty(idx), return; end
        Df.userMapping{idx} = Df.proposed{idx};
        fig.UserData.importDraft = Df;
        updateMappingTable();
    end

    function selectMultipleMappingColumns()
        Df = fig.UserData.importDraft;
        if isempty(Df.headers)
            uialert(fig,'Inspect a source file before selecting columns.','Column mapping');
            return;
        end
        [idx,ok] = listdlg('PromptString','Select one or more source columns:', ...
            'SelectionMode','multiple','ListString',Df.headers,'ListSize',[360 320]);
        if ~ok || isempty(idx), return; end
        roleIdx = find(strcmp(Df.roles,mappingRoleDD.Value),1);
        Df.userMapping{roleIdx} = strjoin(Df.headers(idx),'; ');
        Df.validationStatus = 'Mapping edited';
        fig.UserData.importDraft = Df;
        updateMappingTable();
    end

    function validateImportDraft()
        W = fig.UserData.workspace;
        Df = fig.UserData.importDraft;
        warnings = {};
        errors = {};
        if isempty(W.sessionPath), errors{end+1} = 'An active session is required.'; end
        if isempty(Df.sourceFile), errors{end+1} = 'No source file has been inspected.'; end
        for ii = 1:numel(Df.roles)
            mapValue = Df.userMapping{ii};
            missing = isempty(mapValue) || startsWith(mapValue,'<');
            if Df.required(ii) && missing
                errors{end+1} = ['Required role is not mapped: ' Df.roles{ii}]; %#ok<AGROW>
            elseif ~Df.required(ii) && missing
                warnings{end+1} = ['Optional role is not mapped: ' Df.roles{ii}]; %#ok<AGROW>
            elseif ~startsWith(mapValue,'<')
                mappedHeaders = strtrim(strsplit(mapValue,';'));
                missingHeaders = mappedHeaders(~ismember(mappedHeaders,Df.headers));
                if ~isempty(missingHeaders)
                    errors{end+1} = sprintf('Role %s references unavailable column(s): %s', ...
                        Df.roles{ii},strjoin(missingHeaders,', ')); %#ok<AGROW>
                end
            end
        end
        if isempty(errors)
            Df.validationStatus = 'Mapping valid for MS2B import';
            Df.warnings = warnings;
            msg = sprintf('Draft validation passed. %d warning(s). Import after measurement basis and units are reviewed.',numel(warnings));
            dataArchitectureStatus.Text = msg;
            appendSessionLog('ImportDraftValidated',msg,Df.sourceFile);
        else
            Df.validationStatus = 'Validation failed';
            Df.warnings = [errors warnings];
            msg = strjoin(errors,newline);
            dataArchitectureStatus.Text = ['Validation failed: ' strjoin(errors,' | ')];
            uialert(fig,msg,'Import draft validation');
        end
        fig.UserData.importDraft = Df;
    end

    function saveImportMappingProfile()
        W = fig.UserData.workspace;
        Df = fig.UserData.importDraft;
        if isempty(W.sessionPath) || isempty(Df.sourceFile) || isempty(Df.roles)
            uialert(fig,'Load a session and inspect a source file before saving a mapping profile.','Mapping profile');
            return;
        end
        answ = inputdlg({'Profile name:'},'Save import mapping profile',[1 55]);
        if isempty(answ), return; end
        profileName = strtrim(answ{1});
        if isempty(profileName), return; end
        folder = fullfile(W.sessionPath,'data','import_profiles');
        ensureFolder(folder);
        jsonPath = fullfile(folder,[safeFolderKey(profileName) '.json']);
        regPath = fullfile(W.sessionPath,'data','ImportProfileRegistry.csv');
        H = importProfileRegistryHeaders();
        T = readRegistryTable(regPath,H);
        idx = find(strcmpi(strtrim(T.ProfileName),profileName) & ...
            strcmpi(strtrim(T.Equipment),equipmentDD.Value) & ...
            strcmpi(strtrim(T.Experiment),experimentDD.Value),1);
        nowText = timestampNow();
        if isempty(idx)
            profileID = makeEntityID('IPR');
            idx = height(T)+1;
            T(idx,:) = emptyStringTableWithRows(T.Properties.VariableNames,1);
            T.ProfileID(idx) = string(profileID);
            T.CreatedAt(idx) = string(nowText);
        else
            profileID = char(T.ProfileID(idx));
            if isempty(profileID)
                profileID = makeEntityID('IPR');
                T.ProfileID(idx) = string(profileID);
            end
        end
        Pm = struct('profileID',profileID,'profileName',profileName, ...
            'equipment',equipmentDD.Value,'experiment',experimentDD.Value, ...
            'roles',{Df.roles},'required',Df.required,'userMapping',{Df.userMapping}, ...
            'sourceHeaders',{Df.headers},'measurementBasis',measurementBasisDD.Value, ...
            'inputUnit',inputUnitEdit.Value,'pairReplicatesBySuffix',pairReplicatesCB.Value, ...
            'registryFallback',registryFallbackCB.Value,'allowUnregistered',allowUnregisteredCB.Value, ...
            'createdAt',timestampNow(),'appVersion',fig.UserData.version);
        writeJsonFile(jsonPath,Pm);
        T.ProfileName(idx) = string(profileName);
        T.Equipment(idx) = string(equipmentDD.Value);
        T.Experiment(idx) = string(experimentDD.Value);
        T.JsonPath(idx) = string(jsonPath);
        T.ModifiedAt(idx) = string(nowText);
        T.AppVersion(idx) = string(fig.UserData.version);
        writetable(T,regPath);
        appendSessionLog('ImportProfileSaved',['Profile=' profileName],jsonPath);
        dataArchitectureStatus.Text = ['Saved mapping profile: ' profileName];
    end

    function loadImportMappingProfile()
        W = fig.UserData.workspace;
        startDir = pwd;
        if ~isempty(W.sessionPath), startDir = fullfile(W.sessionPath,'data','import_profiles'); end
        [file,path] = uigetfile('*.json','Load import mapping profile',startDir);
        if isequal(file,0), return; end
        Pm = readJsonFile(fullfile(path,file));
        if ~isfield(Pm,'roles') || ~isfield(Pm,'userMapping')
            uialert(fig,'The selected JSON is not a valid LAMP import mapping profile.','Mapping profile');
            return;
        end
        Df = fig.UserData.importDraft;
        profileRoles = cellstr(string(Pm.roles));
        profileMap = cellstr(string(Pm.userMapping));
        for ii = 1:numel(Df.roles)
            j = find(strcmpi(profileRoles,Df.roles{ii}),1);
            if ~isempty(j) && j <= numel(profileMap), Df.userMapping{ii} = profileMap{j}; end
        end
        Df.validationStatus = 'Profile loaded';
        fig.UserData.importDraft = Df;
        if isfield(Pm,'measurementBasis') && ismember(char(string(Pm.measurementBasis)),measurementBasisDD.Items)
            measurementBasisDD.Value = char(string(Pm.measurementBasis));
        end
        if isfield(Pm,'inputUnit'), inputUnitEdit.Value = char(string(Pm.inputUnit)); end
        if isfield(Pm,'pairReplicatesBySuffix'), pairReplicatesCB.Value = logical(Pm.pairReplicatesBySuffix); end
        if isfield(Pm,'registryFallback'), registryFallbackCB.Value = logical(Pm.registryFallback); end
        if isfield(Pm,'allowUnregistered'), allowUnregisteredCB.Value = logical(Pm.allowUnregistered); end
        updateMappingTable();
        dataArchitectureStatus.Text = ['Loaded mapping profile: ' file];
    end

    function clearImportDraft(showStatus)
        if nargin < 1, showStatus = true; end
        fig.UserData.importDraft = defaultImportDraft();
        sourceFileEdit.Value = 'No source file selected';
        sourceSheetDD.Items = {'<none>'};
        sourceSheetDD.Value = '<none>';
        importPreviewTable.Data = table();
        resetMappingForContract();
        if showStatus, dataArchitectureStatus.Text = 'Import draft cleared.'; end
    end

    function refreshDatasetRegistry()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath) || ~isfolder(W.sessionPath)
            datasetTable.Data = table();
            datasetStatus.Text = 'No active session. DatasetRegistry.csv is session-specific.';
            return;
        end
        ensureSessionDataRegistries(W.sessionPath);
        p = fullfile(W.sessionPath,'data','DatasetRegistry.csv');
        T = readRegistryTable(p,datasetRegistryHeaders());
        datasetTable.Data = T;
        fig.UserData.selectedDatasetRow = [];
        datasetStatus.Text = sprintf('%d dataset record(s). Select an MS2B row and click Overlay selected.',height(T));
    end

    function openDatasetRegistry()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath), uialert(fig,'Load a session first.','Dataset registry'); return; end
        ensureSessionDataRegistries(W.sessionPath);
        openFilePath(fullfile(W.sessionPath,'data','DatasetRegistry.csv'));
    end

    function openStandardizedFolder()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath), uialert(fig,'Load a session first.','Data folder'); return; end
        p = fullfile(W.sessionPath,'data','standardized'); ensureFolder(p); openFolderPath(p);
    end

    function openDerivedFolder()
        W = fig.UserData.workspace;
        if isempty(W.sessionPath), uialert(fig,'Load a session first.','Data folder'); return; end
        p = fullfile(W.sessionPath,'data','derived'); ensureFolder(p); openFolderPath(p);
    end

    function commitImportDraft()
        W = fig.UserData.workspace;
        Df = fig.UserData.importDraft;
        if ~strcmp(equipmentDD.Value,'Bartington MS2B') || ~strcmp(experimentDD.Value,'chi_frequency')
            uialert(fig,'Only Bartington MS2B chi_frequency data can be imported. Other inspectors remain staging-only.','Import scope');
            return;
        end
        [errors,warnings] = validateImportDraftForCommit(Df,W);
        if ~isempty(errors)
            uialert(fig,strjoin(errors,newline),'MS2B import validation');
            dataArchitectureStatus.Text = ['Commit blocked: ' strjoin(errors,' | ')];
            return;
        end
        basisText = measurementBasisDD.Value;
        unitText = strtrim(inputUnitEdit.Value);
        if strcmp(basisText,'Unspecified / confirm')
            warnings{end+1} = 'MeasurementBasisUnspecified'; %#ok<AGROW>
        end
        if isempty(unitText)
            unitText = 'unspecified';
            warnings{end+1} = 'InputUnitUnspecified'; %#ok<AGROW>
        end
        try
            Tsrc = readSourceTablePreserveHeaders(Df.sourceFile,Df.sheet);
            [Long,Derived,importWarnings] = parseMS2BChiFrequency(Tsrc,Df,basisText,unitText);
            warnings = [warnings importWarnings];
            if isempty(Derived) || height(Derived) == 0
                error('No source rows contained a sample code plus at least one valid LF and HF measurement.');
            end

            fileID = makeEntityID('FIL');
            Derived.FileID(:) = string(fileID);
            Long.FileID(:) = string(fileID);
            [eqFolder,expFolder] = selectedDataFolderNames();
            rawFolder = fullfile(W.sessionPath,'data','raw',eqFolder,expFolder);
            stdFolder = fullfile(W.sessionPath,'data','standardized');
            derFolder = fullfile(W.sessionPath,'data','derived');
            ensureFolder(rawFolder); ensureFolder(stdFolder); ensureFolder(derFolder);
            [~,baseName,ext] = fileparts(Df.sourceFile);
            rawPath = makeUniqueFilePath(rawFolder,sprintf('%s_%s%s', ...
                datestr(now,'yyyymmdd_HHMMSS'),safeFolderKey(baseName),ext));
            [okCopy,msgCopy] = copyfile(Df.sourceFile,rawPath,'f');
            if ~okCopy, error('Could not preserve the source file in raw/: %s',msgCopy); end

            for ii = 1:height(Derived)
                datasetID = makeEntityID('DAT');
                Derived.DatasetID(ii) = string(datasetID);
                Long.DatasetID(Long.SourceRow == Derived.SourceRow(ii)) = string(datasetID);
            end
            stdPath = fullfile(stdFolder,sprintf('MS2B_chi_frequency_%s_long.csv',fileID));
            derPath = fullfile(derFolder,sprintf('MS2B_chi_frequency_%s_summary.csv',fileID));
            writetable(Long,stdPath);
            writetable(Derived,derPath);

            mapFolder = fullfile(W.sessionPath,'data','import_profiles','history');
            ensureFolder(mapFolder);
            mapPath = fullfile(mapFolder,[fileID '_mapping.json']);
            mapSnapshot = struct('FileID',fileID,'Equipment',equipmentDD.Value, ...
                'Experiment',experimentDD.Value,'SourceFile',Df.sourceFile, ...
                'Worksheet',Df.sheet,'Roles',{Df.roles},'UserMapping',{Df.userMapping}, ...
                'MeasurementBasis',basisText,'InputUnit',unitText, ...
                'PairReplicatesBySuffix',pairReplicatesCB.Value, ...
                'RegistryFallback',registryFallbackCB.Value, ...
                'AppVersion',fig.UserData.version,'CommittedAt',timestampNow());
            writeJsonFile(mapPath,mapSnapshot);

            fileInfo = dir(Df.sourceFile);
            hashText = fileSHA256(Df.sourceFile);
            allQC = unique([warnings(:); cellstr(Derived.QCFlags(:))],'stable');
            allQC = allQC(~cellfun(@isempty,allQC));
            if isempty(allQC), validationText = 'Valid'; else, validationText = 'ImportedWithWarnings'; end
            manifestPath = fullfile(W.sessionPath,'logs','ImportManifest.csv');
            ensureCsvWithHeaders(manifestPath,importManifestHeaders());
            appendCsvRow(manifestPath,{timestampNow(),fileID,Df.sourceName,Df.sourceFile,rawPath, ...
                fileInfo.bytes,hashText,Df.sheet,'MS2B_chi_frequency_v6.2', ...
                equipmentDD.Value,experimentDD.Value,unitText,mapPath,validationText, ...
                strjoin(allQC,'; '),stdPath,derPath});

            appendMS2BDatasetRegistry(Derived,fileID,Df.sourceFile,rawPath,stdPath,derPath, ...
                basisText,unitText,mapPath);
            appendSessionLog('MS2BImportCommitted',sprintf('%d sample dataset(s); %s',height(Derived),validationText),derPath);
            appendUserSessionLog('MS2BImportCommitted',validationText,sprintf('%d sample dataset(s)',height(Derived)));
            refreshDatasetRegistry();
            activateMeasuredChiFFromFiles(char(Derived.DatasetID(1)),derPath,stdPath);
            tg.SelectedTab = tabChi;
            dataArchitectureStatus.Text = sprintf('Imported %d MS2B sample(s). Raw, standardized and derived files were written.',height(Derived));
            ms2bOptionsStatus.Text = sprintf('Last import: %d sample(s), %d standardized replicate rows, %d warning flag(s).', ...
                height(Derived),height(Long),numel(allQC));
            uialert(fig,sprintf(['MS2B import completed.\n\nSamples: %d\nReplicate rows: %d\n' ...
                'Raw copy:\n%s\n\nDerived summary:\n%s'],height(Derived),height(Long),rawPath,derPath), ...
                'MS2B import complete','Icon','success');
        catch ME
            appendSessionLog('MS2BImportFailed',ME.message,Df.sourceFile);
            dataArchitectureStatus.Text = ['MS2B import failed: ' ME.message];
            uialert(fig,ME.message,'MS2B import failed');
        end
    end

    function [errors,warnings] = validateImportDraftForCommit(Df,W)
        errors = {}; warnings = {};
        if isempty(W.sessionPath) || ~isfolder(W.sessionPath)
            errors{end+1} = 'An active user/project/session is required.';
        end
        if isempty(Df.sourceFile) || ~isfile(Df.sourceFile)
            errors{end+1} = 'No valid source file has been inspected.';
        end
        for ii = 1:numel(Df.roles)
            mapValue = Df.userMapping{ii};
            missing = isempty(mapValue) || startsWith(mapValue,'<');
            if Df.required(ii) && missing
                errors{end+1} = ['Required role is not mapped: ' Df.roles{ii}]; %#ok<AGROW>
            elseif ~Df.required(ii) && missing
                warnings{end+1} = ['OptionalMappingMissing_' safeFolderKey(Df.roles{ii})]; %#ok<AGROW>
            elseif ~missing
                mappedHeaders = strtrim(strsplit(mapValue,';'));
                bad = mappedHeaders(~ismember(mappedHeaders,Df.headers));
                if ~isempty(bad)
                    errors{end+1} = sprintf('Role %s references unavailable column(s): %s', ...
                        Df.roles{ii},strjoin(bad,', ')); %#ok<AGROW>
                end
            end
        end
    end

    function [Long,Derived,globalWarnings] = parseMS2BChiFrequency(T,Df,basisText,unitText)
        W = fig.UserData.workspace;
        globalWarnings = {};
        nRows = height(T);
        loc = mappedTextColumn(T,Df,'Location code',nRows);
        sample = mappedTextColumn(T,Df,'Sample code',nRows);
        subsample = mappedTextColumn(T,Df,'Subsample code',nRows);
        aliquot = mappedTextColumn(T,Df,'Aliquot code',nRows);
        notes = mappedTextColumn(T,Df,'Notes',nRows);
        volume = mappedNumericColumn(T,Df,'Volume',nRows);
        weight = mappedNumericColumn(T,Df,'Weight',nRows);
        depth = mappedNumericColumn(T,Df,'Depth',nRows);
        lfCols = mappedColumnsForRole(Df,'LF replicate group');
        hfCols = mappedColumnsForRole(Df,'HF replicate group');
        if isempty(lfCols) || isempty(hfCols)
            error('LF and HF replicate groups must each contain at least one source column.');
        end
        LF = sourceNumericMatrix(T,lfCols);
        HF = sourceNumericMatrix(T,hfCols);

        % Standardized long-format accumulators.
        dDataset = strings(0,1); dFile = strings(0,1); dUser = strings(0,1);
        dProject = strings(0,1); dSession = strings(0,1); dLocation = strings(0,1);
        dSample = strings(0,1); dSub = strings(0,1); dAliquot = strings(0,1);
        dEquipment = strings(0,1); dExperiment = strings(0,1); dBand = strings(0,1);
        dFreq = zeros(0,1); dRepLabel = strings(0,1); dRepNum = nan(0,1);
        dValue = zeros(0,1); dUnit = strings(0,1); dBasis = strings(0,1);
        dVolume = nan(0,1); dWeight = nan(0,1); dDepth = nan(0,1);
        dSourceRow = zeros(0,1); dSourceColumn = strings(0,1); dSourceFile = strings(0,1);
        dImported = strings(0,1);

        % Derived summary accumulators.
        sDataset = strings(0,1); sFile = strings(0,1); sUser = strings(0,1);
        sProject = strings(0,1); sSession = strings(0,1); sLocation = strings(0,1);
        sSample = strings(0,1); sSub = strings(0,1); sAliquot = strings(0,1);
        sVolume = nan(0,1); sWeight = nan(0,1); sDepth = nan(0,1);
        sLFN = zeros(0,1); sLFMean = nan(0,1); sLFSD = nan(0,1); sLFSE = nan(0,1);
        sHFN = zeros(0,1); sHFMean = nan(0,1); sHFSD = nan(0,1); sHFSE = nan(0,1);
        sPairN = zeros(0,1); sCov = nan(0,1); sCorr = nan(0,1);
        sAbs = nan(0,1); sAbsSD = nan(0,1); sAbsSE = nan(0,1);
        sPct = nan(0,1); sPctSD = nan(0,1); sPctSE = nan(0,1);
        sBasis = strings(0,1); sUnit = strings(0,1); sQC = strings(0,1);
        sNotes = strings(0,1); sSourceRow = zeros(0,1); sImported = strings(0,1);

        sourceKeys = strings(nRows,1);
        for rr = 1:nRows
            sample(rr) = strtrim(sample(rr));
            if strlength(sample(rr)) == 0
                if any(isfinite(LF(rr,:))) || any(isfinite(HF(rr,:)))
                    globalWarnings{end+1} = sprintf('SourceRow%d_MissingSampleCode',rr); %#ok<AGROW>
                end
                continue;
            end
            sourceKeys(rr) = sample(rr) + "|" + subsample(rr) + "|" + aliquot(rr);
            lfRowAll = LF(rr,:); hfRowAll = HF(rr,:);
            lfValid = isfinite(lfRowAll); hfValid = isfinite(hfRowAll);
            if ~any(lfValid) || ~any(hfValid)
                globalWarnings{end+1} = sprintf('SourceRow%d_IncompleteFrequencyData',rr); %#ok<AGROW>
                continue;
            end
            qc = {};
            [loc(rr),volume(rr),weight(rr),depth(rr),registryQC,registered] = ...
                resolveMS2BSampleMetadata(loc(rr),sample(rr),subsample(rr),aliquot(rr), ...
                volume(rr),weight(rr),depth(rr));
            qc = [qc registryQC];
            if ~registered && ~allowUnregisteredCB.Value
                globalWarnings{end+1} = sprintf('SourceRow%d_UnregisteredSampleBlocked',rr); %#ok<AGROW>
                continue;
            end
            lfVals = lfRowAll(lfValid); hfVals = hfRowAll(hfValid);
            [lfN,lfMean,lfSD,lfSE] = sampleStats(lfVals);
            [hfN,hfMean,hfSD,hfSE] = sampleStats(hfVals);
            if lfN == 1, qc{end+1} = 'LF_OneReplicate_SDUnavailable'; end
            if hfN == 1, qc{end+1} = 'HF_OneReplicate_SDUnavailable'; end
            if lfN ~= hfN, qc{end+1} = 'LF_HF_ReplicateCountsDiffer'; end
            if any(~lfValid), qc{end+1} = 'LF_MissingOrNonnumericCell'; end
            if any(~hfValid), qc{end+1} = 'HF_MissingOrNonnumericCell'; end
            [pairLF,pairHF,pairMode] = pairedReplicates(lfRowAll,lfCols,hfRowAll,hfCols,pairReplicatesCB.Value);
            pairN = numel(pairLF); covLH = NaN; corrLH = NaN;
            if pairN >= 2
                Cpair = cov(pairLF,pairHF);
                covLH = Cpair(1,2);
                Rpair = corrcoef(pairLF,pairHF);
                corrLH = Rpair(1,2);
            elseif pairReplicatesCB.Value
                qc{end+1} = 'PairedCovarianceUnavailable';
            end
            if pairReplicatesCB.Value && ~strcmp(pairMode,'suffix')
                qc{end+1} = ['PairingMode_' pairMode];
            end
            [chiAbs,chiAbsSD,chiAbsSE,chiPct,chiPctSD,chiPctSE] = ...
                chiFdStatistics(lfMean,lfSD,lfSE,hfMean,hfSD,hfSE,covLH,pairN,lfN,hfN);
            if lfMean == 0, qc{end+1} = 'ZeroLFMean_ChiFdUndefined'; end
            if isfinite(hfMean) && isfinite(lfMean) && hfMean > lfMean
                qc{end+1} = 'HFMeanGreaterThanLFMean';
            end
            if ~isfinite(volume(rr)) || volume(rr) <= 0, qc{end+1} = 'VolumeMissingOrInvalid'; end
            if ~isfinite(weight(rr)) || weight(rr) <= 0, qc{end+1} = 'WeightMissingOrInvalid'; end
            if ~isfinite(depth(rr)), qc{end+1} = 'DepthMissing'; end
            if strcmp(basisText,'Unspecified / confirm'), qc{end+1} = 'MeasurementBasisUnspecified'; end
            if strcmp(unitText,'unspecified'), qc{end+1} = 'InputUnitUnspecified'; end
            qc = unique(qc,'stable');
            qcText = strjoin(qc,'; ');
            importedAt = string(timestampNow());
            sourceRow = rr;

            % Summary row. DatasetID and FileID are filled after parsing.
            sDataset(end+1,1) = ""; sFile(end+1,1) = ""; sUser(end+1,1) = string(W.userID);
            sProject(end+1,1) = string(W.projectID); sSession(end+1,1) = string(W.sessionID);
            sLocation(end+1,1) = loc(rr); sSample(end+1,1) = sample(rr);
            sSub(end+1,1) = subsample(rr); sAliquot(end+1,1) = aliquot(rr);
            sVolume(end+1,1) = volume(rr); sWeight(end+1,1) = weight(rr); sDepth(end+1,1) = depth(rr);
            sLFN(end+1,1) = lfN; sLFMean(end+1,1) = lfMean; sLFSD(end+1,1) = lfSD; sLFSE(end+1,1) = lfSE;
            sHFN(end+1,1) = hfN; sHFMean(end+1,1) = hfMean; sHFSD(end+1,1) = hfSD; sHFSE(end+1,1) = hfSE;
            sPairN(end+1,1) = pairN; sCov(end+1,1) = covLH; sCorr(end+1,1) = corrLH;
            sAbs(end+1,1) = chiAbs; sAbsSD(end+1,1) = chiAbsSD; sAbsSE(end+1,1) = chiAbsSE;
            sPct(end+1,1) = chiPct; sPctSD(end+1,1) = chiPctSD; sPctSE(end+1,1) = chiPctSE;
            sBasis(end+1,1) = string(basisText); sUnit(end+1,1) = string(unitText);
            sQC(end+1,1) = string(qcText); sNotes(end+1,1) = notes(rr);
            sSourceRow(end+1,1) = sourceRow; sImported(end+1,1) = importedAt;

            % Long LF rows.
            for cc = find(lfValid)
                dDataset(end+1,1) = ""; dFile(end+1,1) = ""; dUser(end+1,1) = string(W.userID);
                dProject(end+1,1) = string(W.projectID); dSession(end+1,1) = string(W.sessionID);
                dLocation(end+1,1) = loc(rr); dSample(end+1,1) = sample(rr); dSub(end+1,1) = subsample(rr); dAliquot(end+1,1) = aliquot(rr);
                dEquipment(end+1,1) = "Bartington MS2B"; dExperiment(end+1,1) = "chi_frequency"; dBand(end+1,1) = "LF";
                dFreq(end+1,1) = fig.UserData.instrumentRegistry.MS2.MS2B_LF_Hz;
                dRepLabel(end+1,1) = string(lfCols{cc}); dRepNum(end+1,1) = replicateNumber(lfCols{cc});
                dValue(end+1,1) = lfRowAll(cc); dUnit(end+1,1) = string(unitText); dBasis(end+1,1) = string(basisText);
                dVolume(end+1,1) = volume(rr); dWeight(end+1,1) = weight(rr); dDepth(end+1,1) = depth(rr);
                dSourceRow(end+1,1) = sourceRow; dSourceColumn(end+1,1) = string(lfCols{cc});
                dSourceFile(end+1,1) = string(Df.sourceFile); dImported(end+1,1) = importedAt;
            end
            % Long HF rows.
            for cc = find(hfValid)
                dDataset(end+1,1) = ""; dFile(end+1,1) = ""; dUser(end+1,1) = string(W.userID);
                dProject(end+1,1) = string(W.projectID); dSession(end+1,1) = string(W.sessionID);
                dLocation(end+1,1) = loc(rr); dSample(end+1,1) = sample(rr); dSub(end+1,1) = subsample(rr); dAliquot(end+1,1) = aliquot(rr);
                dEquipment(end+1,1) = "Bartington MS2B"; dExperiment(end+1,1) = "chi_frequency"; dBand(end+1,1) = "HF";
                dFreq(end+1,1) = fig.UserData.instrumentRegistry.MS2.MS2B_HF_Hz;
                dRepLabel(end+1,1) = string(hfCols{cc}); dRepNum(end+1,1) = replicateNumber(hfCols{cc});
                dValue(end+1,1) = hfRowAll(cc); dUnit(end+1,1) = string(unitText); dBasis(end+1,1) = string(basisText);
                dVolume(end+1,1) = volume(rr); dWeight(end+1,1) = weight(rr); dDepth(end+1,1) = depth(rr);
                dSourceRow(end+1,1) = sourceRow; dSourceColumn(end+1,1) = string(hfCols{cc});
                dSourceFile(end+1,1) = string(Df.sourceFile); dImported(end+1,1) = importedAt;
            end
        end

        duplicateKeys = sourceKeys(strlength(sourceKeys)>0);
        if numel(unique(duplicateKeys)) < numel(duplicateKeys)
            globalWarnings{end+1} = 'DuplicateSampleSubsampleAliquotRowsInSource';
        end
        Long = table(dDataset,dFile,dUser,dProject,dSession,dLocation,dSample,dSub,dAliquot, ...
            dEquipment,dExperiment,dBand,dFreq,dRepLabel,dRepNum,dValue,dUnit,dBasis, ...
            dVolume,dWeight,dDepth,dSourceRow,dSourceColumn,dSourceFile,dImported, ...
            'VariableNames',{'DatasetID','FileID','UserID','ProjectID','SessionID', ...
            'LocationCode','SampleCode','SubsampleCode','AliquotCode','Equipment', ...
            'Experiment','FrequencyBand','Frequency_Hz','ReplicateLabel','ReplicateNumber', ...
            'Value','InputUnit','MeasurementBasis','Volume_cc','Weight_g','Depth_cm', ...
            'SourceRow','SourceColumn','SourceFile','ImportedAt'});
        Derived = table(sDataset,sFile,sUser,sProject,sSession,sLocation,sSample,sSub,sAliquot, ...
            sVolume,sWeight,sDepth,sLFN,sLFMean,sLFSD,sLFSE,sHFN,sHFMean,sHFSD,sHFSE, ...
            sPairN,sCov,sCorr,sAbs,sAbsSD,sAbsSE,sPct,sPctSD,sPctSE,sBasis,sUnit,sQC, ...
            sNotes,sSourceRow,sImported, ...
            'VariableNames',{'DatasetID','FileID','UserID','ProjectID','SessionID', ...
            'LocationCode','SampleCode','SubsampleCode','AliquotCode','Volume_cc','Weight_g', ...
            'Depth_cm','LF_n','LF_mean','LF_sd','LF_se','HF_n','HF_mean','HF_sd','HF_se', ...
            'Paired_n','LF_HF_covariance','LF_HF_correlation','chi_fd_absolute', ...
            'chi_fd_absolute_sd','chi_fd_absolute_se','chi_fd_percent','chi_fd_percent_sd', ...
            'chi_fd_percent_se','MeasurementBasis','InputUnit','QCFlags','Notes','SourceRow','ImportedAt'});
    end

    function [locCode,volumeValue,weightValue,depthValue,qc,registered] = ...
            resolveMS2BSampleMetadata(locCode,sampleCode,subsampleCode,aliquotCode, ...
            volumeValue,weightValue,depthValue)
        qc = {}; registered = false;
        W = fig.UserData.workspace;
        if isempty(W.projectPath), qc{end+1} = 'NoProjectRegistry'; return; end
        ST = readRegistryTable(fullfile(W.projectPath,'SampleRegistry.csv'),sampleRegistryHeaders());
        if isempty(ST) || height(ST) == 0
            qc{end+1} = 'SampleNotInRegistry'; return;
        end
        idx = find(strcmpi(strtrim(ST.SampleCode),strtrim(sampleCode)));
        if strlength(strtrim(subsampleCode)) > 0
            idx = idx(strcmpi(strtrim(ST.SubsampleCode(idx)),strtrim(subsampleCode)));
        end
        if strlength(strtrim(aliquotCode)) > 0
            idx = idx(strcmpi(strtrim(ST.AliquotCode(idx)),strtrim(aliquotCode)));
        end
        if isempty(idx)
            qc{end+1} = 'SampleNotInRegistry';
            return;
        end
        if numel(idx) > 1, qc{end+1} = 'MultipleRegistryMatches_FirstUsed'; end
        jj = idx(1); registered = true;
        regLoc = strtrim(ST.LocationCode(jj));
        if strlength(locCode) == 0 && registryFallbackCB.Value
            locCode = regLoc; qc{end+1} = 'LocationFromRegistry';
        elseif strlength(locCode)>0 && strlength(regLoc)>0 && ~strcmpi(locCode,regLoc)
            qc{end+1} = 'LocationCodeDiffersFromRegistry';
        end
        if registryFallbackCB.Value
            if ~isfinite(volumeValue)
                [volumeValue,used] = numericStringFallback(ST.Volume_cc(jj));
                if used, qc{end+1} = 'VolumeFromRegistry'; end
            end
            if ~isfinite(weightValue)
                [weightValue,used] = numericStringFallback(ST.Weight_g(jj));
                if used, qc{end+1} = 'WeightFromRegistry'; end
            end
            if ~isfinite(depthValue)
                [depthValue,used] = numericStringFallback(ST.Depth_cm(jj));
                if used, qc{end+1} = 'DepthFromRegistry'; end
            end
        end
    end

    function [v,used] = numericStringFallback(raw)
        v = str2double(strrep(char(string(raw)),',','.'));
        used = isfinite(v);
        if ~used, v = NaN; end
    end

    function cols = mappedColumnsForRole(Df,roleName)
        cols = {};
        idx = find(strcmp(Df.roles,roleName),1);
        if isempty(idx), return; end
        raw = strtrim(Df.userMapping{idx});
        if isempty(raw) || startsWith(raw,'<'), return; end
        cols = cellstr(strtrim(split(string(raw),';')));
        cols = cols(~cellfun(@isempty,cols));
    end

    function values = mappedTextColumn(T,Df,roleName,nRows)
        values = strings(nRows,1);
        cols = mappedColumnsForRole(Df,roleName);
        if isempty(cols), return; end
        raw = T.(cols{1});
        try
            values = string(raw);
        catch
            values = repmat("",nRows,1);
        end
        values(ismissing(values)) = "";
    end

    function values = mappedNumericColumn(T,Df,roleName,nRows)
        values = nan(nRows,1);
        cols = mappedColumnsForRole(Df,roleName);
        if isempty(cols), return; end
        values = sourceColumnToDouble(T.(cols{1}));
    end

    function M = sourceNumericMatrix(T,cols)
        M = nan(height(T),numel(cols));
        for ii = 1:numel(cols)
            M(:,ii) = sourceColumnToDouble(T.(cols{ii}));
        end
    end

    function v = sourceColumnToDouble(raw)
        if isnumeric(raw) || islogical(raw)
            v = double(raw);
        else
            s = string(raw);
            s(ismissing(s)) = "";
            s = strtrim(s);
            s = replace(s,',','.');
            v = str2double(s);
        end
        v = v(:);
    end

    function [n,m,sd,se] = sampleStats(v)
        v = v(isfinite(v)); n = numel(v);
        if n == 0, m = NaN; sd = NaN; se = NaN; return; end
        m = mean(v);
        if n >= 2, sd = std(v,0); se = sd/sqrt(n); else, sd = NaN; se = NaN; end
    end

    function [lfPair,hfPair,modeText] = pairedReplicates(lfValues,lfCols,hfValues,hfCols,usePairing)
        lfPair = []; hfPair = []; modeText = 'disabled';
        if ~usePairing, return; end
        lfNums = cellfun(@replicateNumber,lfCols);
        hfNums = cellfun(@replicateNumber,hfCols);
        common = intersect(lfNums(isfinite(lfNums)),hfNums(isfinite(hfNums)),'stable');
        if ~isempty(common)
            for ii = 1:numel(common)
                a = find(lfNums==common(ii),1); b = find(hfNums==common(ii),1);
                if isfinite(lfValues(a)) && isfinite(hfValues(b))
                    lfPair(end+1,1) = lfValues(a); %#ok<AGROW>
                    hfPair(end+1,1) = hfValues(b); %#ok<AGROW>
                end
            end
            modeText = 'suffix';
        elseif numel(lfValues) == numel(hfValues)
            valid = isfinite(lfValues) & isfinite(hfValues);
            lfPair = lfValues(valid)'; hfPair = hfValues(valid)';
            modeText = 'position';
        else
            modeText = 'unmatched';
        end
    end

    function n = replicateNumber(headerText)
        tok = regexp(char(string(headerText)),'(\d+)(?!.*\d)','tokens','once');
        if isempty(tok), n = NaN; else, n = str2double(tok{1}); end
    end

    function [absVal,absSD,absSE,pctVal,pctSD,pctSE] = ...
            chiFdStatistics(lfMean,lfSD,lfSE,hfMean,hfSD,hfSE,covLH,pairN,nLF,nHF)
        absVal = lfMean - hfMean; absSD = NaN; absSE = NaN;
        pctVal = NaN; pctSD = NaN; pctSE = NaN;
        covForSD = 0;
        if isfinite(covLH), covForSD = covLH; end
        if isfinite(lfSD) && isfinite(hfSD)
            absSD = sqrt(max(0,lfSD^2 + hfSD^2 - 2*covForSD));
        end
        covMean = 0;
        if isfinite(covLH) && pairN >= 2 && pairN == nLF && pairN == nHF
            covMean = covLH/pairN;
        end
        if isfinite(lfSE) && isfinite(hfSE)
            absSE = sqrt(max(0,lfSE^2 + hfSE^2 - 2*covMean));
        end
        if ~isfinite(lfMean) || lfMean == 0 || ~isfinite(hfMean), return; end
        pctVal = 100*(lfMean-hfMean)/lfMean;
        dFdLF = 100*hfMean/(lfMean^2);
        dFdHF = -100/lfMean;
        if isfinite(lfSD) && isfinite(hfSD)
            pctSD = sqrt(max(0,dFdLF^2*lfSD^2 + dFdHF^2*hfSD^2 + 2*dFdLF*dFdHF*covForSD));
        end
        if isfinite(lfSE) && isfinite(hfSE)
            pctSE = sqrt(max(0,dFdLF^2*lfSE^2 + dFdHF^2*hfSE^2 + 2*dFdLF*dFdHF*covMean));
        end
    end

    function appendMS2BDatasetRegistry(Derived,fileID,sourcePath,rawPath,stdPath,derPath,basisText,unitText,mapPath)
        W = fig.UserData.workspace;
        regPath = fullfile(W.sessionPath,'data','DatasetRegistry.csv');
        H = datasetRegistryHeaders();
        R = readRegistryTable(regPath,H);
        for ii = 1:height(Derived)
            row = emptyStringTableWithRows(R.Properties.VariableNames,1);
            row.DatasetID = string(Derived.DatasetID(ii)); row.FileID = string(fileID);
            row.UserID = string(W.userID); row.ProjectID = string(W.projectID); row.SessionID = string(W.sessionID);
            row.Equipment = "Bartington MS2B"; row.Experiment = "chi_frequency";
            row.LocationCode = Derived.LocationCode(ii); row.SampleCode = Derived.SampleCode(ii);
            row.SubsampleCode = Derived.SubsampleCode(ii); row.AliquotCode = Derived.AliquotCode(ii);
            row.SourceFile = string(sourcePath); row.RawCopyPath = string(rawPath);
            row.StandardizedFile = string(stdPath); row.DerivedFile = string(derPath);
            row.MeasurementBasis = string(basisText); row.InputUnit = string(unitText);
            row.ImportProfile = string(mapPath); row.ImporterVersion = "MS2B_chi_frequency_v6.2";
            if strlength(Derived.QCFlags(ii)) == 0, row.ValidationStatus = "Valid"; else, row.ValidationStatus = "ImportedWithWarnings"; end
            row.QCFlags = Derived.QCFlags(ii); row.ImportedAt = string(timestampNow()); row.ModifiedAt = row.ImportedAt;
            R = [R; row]; %#ok<AGROW>
        end
        writetable(R,regPath);
    end

    function p = makeUniqueFilePath(folder,fileName)
        p = fullfile(folder,fileName);
        if ~isfile(p), return; end
        [~,b,e] = fileparts(fileName); k = 2;
        while isfile(p)
            p = fullfile(folder,sprintf('%s_%d%s',b,k,e)); k = k + 1;
        end
    end

    function h = fileSHA256(path)
        h = '';
        fid = fopen(path,'rb');
        if fid < 0, return; end
        cleaner = onCleanup(@()fclose(fid)); %#ok<NASGU>
        bytes = fread(fid,Inf,'*uint8');
        try
            md = java.security.MessageDigest.getInstance('SHA-256');
            md.update(typecast(uint8(bytes),'int8'));
            digest = typecast(md.digest(),'uint8');
            h = lower(reshape(dec2hex(digest,2).',1,[]));
        catch
            h = 'unavailable';
        end
    end

    function selectDatasetRegistryRow(event)
        if isempty(event.Indices), return; end
        fig.UserData.selectedDatasetRow = event.Indices(1);
        T = datasetTable.Data;
        if istable(T) && event.Indices(1) <= height(T)
            try
                datasetStatus.Text = sprintf('Selected: %s | %s | %s', ...
                    char(T.SampleCode(event.Indices(1))),char(T.Equipment(event.Indices(1))),char(T.Experiment(event.Indices(1))));
            catch
            end
        end
    end

    function activateSelectedDatasetOverlay()
        T = datasetTable.Data;
        rr = fig.UserData.selectedDatasetRow;
        if isempty(rr) || ~istable(T) || rr < 1 || rr > height(T)
            uialert(fig,'Select a dataset-registry row first.','Measured overlay'); return;
        end
        if ~strcmpi(char(T.Equipment(rr)),'Bartington MS2B') || ~strcmpi(char(T.Experiment(rr)),'chi_frequency')
            uialert(fig,'Only Bartington MS2B chi_frequency datasets can be overlaid.','Measured overlay'); return;
        end
        activateMeasuredChiFFromFiles(char(T.DatasetID(rr)),char(T.DerivedFile(rr)),char(T.StandardizedFile(rr)));
        tg.SelectedTab = tabChi;
    end

    function activateMeasuredChiFFromFiles(datasetID,derivedPath,standardizedPath)
        if ~isfile(derivedPath) || ~isfile(standardizedPath)
            uialert(fig,'The standardized or derived file recorded for this dataset is missing.','Measured overlay'); return;
        end
        DT = readtable(derivedPath,'TextType','string','VariableNamingRule','preserve');
        LT = readtable(standardizedPath,'TextType','string','VariableNamingRule','preserve');
        idx = find(strcmp(string(DT.DatasetID),string(datasetID)),1);
        if isempty(idx), uialert(fig,'DatasetID was not found in the derived summary.','Measured overlay'); return; end
        A = defaultMeasuredChiFState();
        A.active = true; A.datasetID = datasetID; A.sampleCode = char(DT.SampleCode(idx));
        A.subsampleCode = char(DT.SubsampleCode(idx)); A.aliquotCode = char(DT.AliquotCode(idx));
        A.derivedFile = derivedPath; A.standardizedFile = standardizedPath;
        A.summary = DT(idx,:); A.replicates = LT(strcmp(string(LT.DatasetID),string(datasetID)),:);
        fig.UserData.activeMeasuredChiF = A;
        activeOverlayStatus.Text = sprintf('Active Tab 1 overlay: %s | Dataset %s',A.sampleCode,A.datasetID);
        appendSessionLog('MeasuredOverlayActivated',['DatasetID=' datasetID],derivedPath);
        updateAll();
    end

    function clearMeasuredChiFOverlay()
        fig.UserData.activeMeasuredChiF = defaultMeasuredChiFState();
        activeOverlayStatus.Text = 'No measured dataset is active on Tab 1.';
        updateAll();
    end

    function v = tableNumericScalar(T,varName)
        v = NaN;
        if isempty(T) || ~ismember(varName,T.Properties.VariableNames), return; end
        raw = T.(varName)(1);
        if isnumeric(raw), v = double(raw); else, v = str2double(strrep(char(string(raw)),',','.')); end
    end

    function s = tableTextScalar(T,varName)
        s = '';
        if isempty(T) || ~ismember(varName,T.Properties.VariableNames), return; end
        s = char(string(T.(varName)(1)));
    end

    function openFilePath(p)
        if ~isfile(p)
            uialert(fig,['File does not exist: ' p],'Open file');
            return;
        end
        try
            if ispc
                winopen(p);
            elseif ismac
                system(sprintf('open "%s" &',strrep(p,'"','\"')));
            else
                system(sprintf('xdg-open "%s" >/dev/null 2>&1 &',strrep(p,'"','\"')));
            end
        catch ME
            uialert(fig,['Could not open file: ' ME.message],'Open file');
        end
    end

    function ensureCsvWithHeaders(path,headers)
        if isfile(path), return; end
        ensureFolder(fileparts(path));
        [fid,msg] = fopen(path,'w');
        if fid < 0, error('Could not create CSV file %s: %s',path,msg); end
        cleaner = onCleanup(@()fclose(fid)); %#ok<NASGU>
        fprintf(fid,'%s\n',strjoin(cellfun(@csvEscape,headers,'UniformOutput',false),','));
    end

    function appendCsvRow(path,row)
        [fid,msg] = fopen(path,'a');
        if fid < 0, error('Could not append CSV file %s: %s',path,msg); end
        cleaner = onCleanup(@()fclose(fid)); %#ok<NASGU>
        fprintf(fid,'%s\n',strjoin(cellfun(@csvEscape,row,'UniformOutput',false),','));
    end

    function s = csvEscape(v)
        if isempty(v), s = '""'; return; end
        if isnumeric(v) || islogical(v)
            raw = num2str(v);
        else
            raw = char(string(v));
        end
        raw = strrep(raw,'"','""');
        s = ['"' raw '"'];
    end

    function writeJsonFile(path,S)
        ensureFolder(fileparts(path));
        try
            txt = jsonencode(S,'PrettyPrint',true);
        catch
            txt = jsonencode(S);
        end
        [fid,msg] = fopen(path,'w');
        if fid < 0, error('Could not write JSON file %s: %s',path,msg); end
        cleaner = onCleanup(@()fclose(fid)); %#ok<NASGU>
        fwrite(fid,txt,'char');
    end

    function S = readJsonFile(path)
        S = struct();
        if ~isfile(path), return; end
        try
            S = jsondecode(fileread(path));
        catch
            S = struct();
        end
    end

    function txt = metadataText(S,fieldName,fallback)
        txt = fallback;
        try
            if isstruct(S) && isfield(S,fieldName) && ~isempty(S.(fieldName))
                txt = char(string(S.(fieldName)));
            end
        catch
        end
    end

    function ensureFolder(p)
        if isempty(p), return; end
        if ~isfolder(p)
            [ok,msg] = mkdir(p);
            if ~ok, error('Could not create folder %s: %s',p,msg); end
        end
    end

    function key = safeFolderKey(displayName)
        key = regexprep(strtrim(char(string(displayName))),'[^A-Za-z0-9_-]+','_');
        key = regexprep(key,'_+','_');
        key = regexprep(key,'^[_-]+|[_-]+$','');
        if isempty(key), key = 'LAMP_item'; end
    end

    function key = uniqueFolderKey(base,key0)
        key = key0;
        counter = 2;
        while isfolder(fullfile(base,key))
            key = sprintf('%s_%d',key0,counter);
            counter = counter + 1;
        end
    end

    function id = makeEntityID(prefix)
        id = sprintf('%s-%s-%04d',prefix,datestr(now,'yyyymmddHHMMSSFFF'),randi(9999));
    end

    function t = timestampNow()
        t = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss.SSS'));
    end

    function openFolderPath(p)
        if ~isfolder(p)
            uialert(fig,['Folder does not exist: ' p],'Open folder');
            return;
        end
        try
            if ispc
                winopen(p);
            elseif ismac
                system(sprintf('open "%s" &',strrep(p,'"','\"')));
            else
                system(sprintf('xdg-open "%s" >/dev/null 2>&1 &',strrep(p,'"','\"')));
            end
        catch ME
            uialert(fig,['Could not open folder: ' ME.message],'Open folder');
        end
    end

    function onAppClose()
        try
            W = fig.UserData.workspace;
            if ~isempty(W.sessionPath)
                appendSessionLog('ApplicationClosed','LAMP_M3E window closed','');
                appendUserSessionLog('ApplicationClosed','closed','');
            end
        catch
        end
        delete(fig);
    end

    function onMixTableEdit(event)
        oldData = mixTable.Data;
        invalidCellEdit = false;
        invalidMsg = '';
        try
            idxEvt = event.Indices;
            prevEvt = event.PreviousData;
            prevData = oldData;
            prevData(idxEvt(1),idxEvt(2)) = prevEvt;
            pushHistory(prevData);
            r = idxEvt(1); c = idxEvt(2);
            if c == 1
                fig.UserData.editedMineralRows(r) = true;
            elseif c >= 3 && c <= 9
                allowed = logical(P(r).allowedDomains(:))';
                if ~allowed(c-2)
                    tmpData = double(mixTable.Data);
                    tmpData(r,c) = 0;
                    mixTable.Data = tmpData;
                    fig.UserData.editedComponentCols(r,c-2) = false;
                    invalidCellEdit = true;
                    invalidMsg = sprintf('%s cannot carry %s. Cell reset to 0.',P(r).name,domainNames{c-2});
                else
                    fig.UserData.editedComponentCols(r,c-2) = true;
                end
            end
        catch
            pushHistory(oldData);
        end
        mixTable.Data = formatMixtureTable(sanitizeTable(double(mixTable.Data),false));
        styleMixtureCompatibilityCells();
        if invalidCellEdit
            status.Text = invalidMsg;
            status.FontColor = [0.75 0.10 0.10];
        else
            status.Text = 'Mixture table edits are pending. Press Normalize table, then Apply mixture to update plots/tabs.';
            status.FontColor = [0.75 0.35 0.05];
        end
    end

    function normalizeTableAction()
        pushHistory(mixTable.Data);
        data = sanitizeTable(double(mixTable.Data),false);
        data = normalizeTableWithLocks(data);
        [data,compatNotes] = applyCompatibilityRules(data,true);
        mixTable.Data = formatMixtureTable(data);
        styleMixtureCompatibilityCells();
        if isempty(compatNotes)
            status.Text = 'Mixture table normalized as percentages. Press Apply mixture to update all tabs.';
            status.FontColor = [0.75 0.35 0.05];
        else
            status.Text = ['Normalized; incompatible entries reset to compatible defaults: ' strjoin(compatNotes,'; ') '. Press Apply mixture.'];
            status.FontColor = [0.75 0.10 0.10];
        end
    end

    function applyMixtureAction()
        pushHistory(fig.UserData.appliedMixData);
        data = sanitizeTable(double(mixTable.Data),false);
        data = normalizeTableWithLocks(data);
        [data,compatNotes] = applyCompatibilityRules(data,true);
        data = formatMixtureTable(data);
        mixTable.Data = data;
        styleMixtureCompatibilityCells();
        fig.UserData.appliedMixData = data;
        clearMixtureLocks();
        updateAll();
        if isempty(compatNotes)
            status.Text = 'Mixture applied to all tabs.';
            status.FontColor = [0.10 0.45 0.10];
        else
            status.Text = ['Mixture applied with compatibility corrections: ' strjoin(compatNotes,'; ')];
            status.FontColor = [0.75 0.10 0.10];
        end
    end

    function setAutoUpdate()
        fig.UserData.autoUpdate = ckAuto.Value;
        if ckAuto.Value
            status.Text = 'Auto-update ON. Updating all tabs.';
            updateAll();
        else
            status.Text = 'Auto-update OFF. Press Update all after edits.';
        end
    end

    function onTitanoChanged()
        % Composition selector. Changes the shared library P.
        setTitanoComposition(tmDD.Value);
        maybeUpdateAll();
        if ckAuto.Value && ~startsWith(status.Text,'Update failed')
            status.Text = titanoSummary(P(2).tmX);
        end
    end

    function setTitanoComposition(tmName)
        if ~any(strcmp(tmDD.Items,tmName)), return; end
        tmDD.Value = tmName;
        xTi = str2double(tmName(3:end))/100;
        P = applyTitanoComposition(P,xTi);
        fig.UserData.mineralLibrary = P;
        tmDD.Tooltip = titanoSummary(xTi);
    end

    function maybeUpdateAll()
        if ckAuto.Value
            try
                updateAll();
            catch ME
                status.Text = ['Update failed: ' ME.message];
                status.FontColor = [0.75 0.10 0.10];
            end
        else
            status.Text = 'Pending edits. Press Update all.';
            status.FontColor = [0.75 0.35 0.05];
        end
    end

    function applyGlobalSpreadAndUpdate()
        if exist('spreadTable','var') && isvalid(spreadTable)
            spreadTable.Data = repmat([edSizeCV.Value edBoundarySpread.Value],numel(mineralNames),1);
        end
        maybeUpdateAll();
    end

    function onSpreadTableEdit(event)
        Dtab = spreadTable.Data;
        if isempty(Dtab) || ~isnumeric(Dtab)
            Dtab = repmat([edSizeCV.Value edBoundarySpread.Value],numel(mineralNames),1);
        end
        Dtab = double(Dtab);
        Dtab(:,1) = max(5,min(200,Dtab(:,1)));   % size spread can be broad for exploratory mixtures
        Dtab(:,2) = max(5,min(100,Dtab(:,2)));   % boundary spread is kept narrower for clearer transition curves
        spreadTable.Data = Dtab;
        idxs = [];
        try
            idxs = event.Indices;
        catch
            idxs = [];
        end
        if ~isempty(idxs)
            status.Text = sprintf('Updated %s spread setting. Press Domains from size or Apply mixture as needed.',mineralNames{idxs(1)});
        else
            status.Text = 'Updated spread settings.';
        end
        status.FontColor = [0.75 0.35 0.05];
        maybeUpdateAll();
    end

    function v = getMineralSizeSpreadVector()
        v = edSizeCV.Value*ones(numel(mineralNames),1);
        try
            if exist('spreadTable','var') && isvalid(spreadTable) && isnumeric(spreadTable.Data)
                Dtab = double(spreadTable.Data);
                if size(Dtab,1) == numel(mineralNames) && size(Dtab,2) >= 1
                    v = Dtab(:,1);
                end
            end
        catch
        end
        v = max(5,min(200,v(:)));
    end

    function v = getMineralBoundarySpreadVector()
        v = edBoundarySpread.Value*ones(numel(mineralNames),1);
        try
            if exist('spreadTable','var') && isvalid(spreadTable) && isnumeric(spreadTable.Data)
                Dtab = double(spreadTable.Data);
                if size(Dtab,1) == numel(mineralNames) && size(Dtab,2) >= 2
                    v = Dtab(:,2);
                end
            end
        catch
        end
        v = max(5,min(100,v(:)));
    end

    function pushHistory(dataToSave)
        if nargin < 1 || isempty(dataToSave)
            dataToSave = mixTable.Data;
        end
        H = fig.UserData.mixHistory;
        H{end+1} = dataToSave;
        if numel(H) > fig.UserData.historyMax
            H = H(end-fig.UserData.historyMax+1:end);
        end
        fig.UserData.mixHistory = H;
    end

    function undoMixture()
        H = fig.UserData.mixHistory;
        if isempty(H)
            status.Text = 'No previous mixture table state in history.';
            return;
        end
        mixTable.Data = formatMixtureTable(sanitizeTable(double(H{end}),false));
        styleMixtureCompatibilityCells();
        H(end) = [];
        fig.UserData.mixHistory = H;
        status.Text = sprintf('Undo applied to table. Press Apply mixture to update tabs. %d saved state(s) remain.',numel(H));
        status.FontColor = [0.75 0.35 0.05];
    end

    function saveCurrentConfig()
        C = fig.UserData.savedConfigs;
        newName = sprintf('Mixture %d',numel(C)+1);
        data = normalizeTableWithLocks(sanitizeTable(double(mixTable.Data),false));
        data = formatMixtureTable(data);
        C(end+1).name = newName;
        C(end).data = struct('version',fig.UserData.version, ...
            'savedAt',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss')), ...
            'mixData',data,'basis',basisDD.Value, ...
            'magConcPct',edConc.Value,'magConcUnknown',ckConcUnknown.Value, ...
            'titanoComposition',tmDD.Value);
        fig.UserData.savedConfigs = C;
        refreshSavedConfigDropdown(newName);
        writeMixtureTextFile(newName,data);
        status.Text = ['Saved mixture: ' newName ' (table only; text copy saved in mixtures/).'];
    end

    function loadSelectedConfig()
        C = fig.UserData.savedConfigs;
        if isempty(C) || strcmp(savedDD.Value,'(none)')
            status.Text = 'No saved mixture selected.';
            return;
        end
        idx = find(strcmp({C.name},savedDD.Value),1);
        if isempty(idx), return; end
        pushHistory(mixTable.Data);
        if isstruct(C(idx).data) && isfield(C(idx).data,'mixData')
            if isfield(C(idx).data,'titanoComposition'), setTitanoComposition(C(idx).data.titanoComposition); end
            loadedTbl = double(C(idx).data.mixData);
            if isfield(C(idx).data,'basis') && ~strcmp(C(idx).data.basis,basisDD.Value)
                concSaved = NaN;
                if strcmp(C(idx).data.basis,'Magnetic fraction %') && ~C(idx).data.magConcUnknown
                    concSaved = C(idx).data.magConcPct;
                end
                [loadedTbl,concOut] = convertTableBasis(loadedTbl,C(idx).data.basis,basisDD.Value,concSaved);
                setConcFromConversion(concOut);
            elseif isfield(C(idx).data,'basis') && strcmp(C(idx).data.basis,'Magnetic fraction %')
                edConc.Value = C(idx).data.magConcPct; ckConcUnknown.Value = C(idx).data.magConcUnknown;
            end
            mixTable.Data = formatMixtureTable(sanitizeTable(loadedTbl,false));
            styleMixtureCompatibilityCells();
        else
            mixTable.Data = formatMixtureTable(sanitizeTable(double(C(idx).data),false));
            styleMixtureCompatibilityCells();
        end
        clearMixtureLocks();
        status.Text = ['Loaded mixture: ' C(idx).name '. Press Apply mixture to update tabs.'];
        status.FontColor = [0.75 0.35 0.05];
    end

    function snap = currentScenarioSnapshot()
        snap = struct();
        snap.version = fig.UserData.version;
        snap.savedAt = char(datetime('now','Format','yyyy-MM-dd HH:mm:ss'));
        snap.preset = presetDD.Value;
        snap.abundanceBasis = basisDD.Value;
        snap.titanoComposition = tmDD.Value;
        snap.measuredHyst = fig.UserData.measuredHyst;
        snap.dayLimits = dayLimitsDD.Value;
        snap.magConcPct = edConc.Value;
        snap.magConcUnknown = ckConcUnknown.Value;
        snap.chiMeasured = edChiMeas.Value;
        snap.sizeCV_percent = edSizeCV.Value;
        snap.boundarySpread_percent = edBoundarySpread.Value;
        snap.perMineralSpreadTable = spreadTable.Data;
        snap.grainPlotMode = grainPlotModeDD.Value;
        snap.mixData = sanitizeTable(double(fig.UserData.appliedMixData),true);
        snap.anisStrength_pct = slAnis.Value;
        snap.angle_deg = edAngle.Value;
        snap.fabric = fabricDD.Value;
        snap.shapeModel = shapeModelDD.Value;
        snap.ARM_bias_uT = edBias.Value;
        snap.ARM_AF_peak_mT = edArmPeak.Value;
        snap.MT_field_mT = edMTField.Value;
        snap.goethiteAlteration = ckGoethite.Value;
        snap.IRM_steps = edIRMSteps.Value;
        snap.backfield_steps = edBackSteps.Value;
        snap.ARM_steps = edARMSteps.Value;
        snap.AF_steps = edAFSteps.Value;
        snap.Thermal_steps = edThermalSteps.Value;
        snap.Lowrie_steps = edLowrieSteps.Value;
        snap.MT_highT_steps = edMTSteps.Value;
        snap.workspaceContext = workspaceContextStruct();
    end

    function restoreScenarioSnapshot(snap)
        if isnumeric(snap)
            % Backward compatibility with mixture-only saved configs.
            mixTable.Data = formatMixtureTable(sanitizeTable(double(snap),true));
            styleMixtureCompatibilityCells();
            fig.UserData.appliedMixData = mixTable.Data;
            return;
        end
        if ~isstruct(snap) || ~isfield(snap,'mixData')
            status.Text = 'Selected scenario is not readable.';
            return;
        end
        if isfield(snap,'titanoComposition')
            setTitanoComposition(snap.titanoComposition);
        else
            setTitanoComposition('TM35');   % older files have no composition
        end
        mixTable.Data = formatMixtureTable(sanitizeTable(double(snap.mixData),true));
        styleMixtureCompatibilityCells();
        fig.UserData.appliedMixData = mixTable.Data;
        clearMixtureLocks();
        if isfield(snap,'preset') && any(strcmp(presetDD.Items,snap.preset)), presetDD.Value = snap.preset; end
        if isfield(snap,'abundanceBasis') && any(strcmp(basisDD.Items,snap.abundanceBasis)), basisDD.Value = snap.abundanceBasis; end
        if isfield(snap,'measuredHyst') && isstruct(snap.measuredHyst), fig.UserData.measuredHyst = snap.measuredHyst; end
        if isfield(snap,'dayLimits') && any(strcmp(dayLimitsDD.Items,snap.dayLimits)), dayLimitsDD.Value = snap.dayLimits; end
        if isfield(snap,'magConcPct'), edConc.Value = max(1e-6,min(100,snap.magConcPct)); end
        if isfield(snap,'magConcUnknown'), ckConcUnknown.Value = logical(snap.magConcUnknown); end
        if isfield(snap,'chiMeasured'), edChiMeas.Value = char(snap.chiMeasured); end
        refreshBasisControls();
        if isfield(snap,'sizeCV_percent'), edSizeCV.Value = max(5,min(200,snap.sizeCV_percent)); end
        if isfield(snap,'boundarySpread_percent'), edBoundarySpread.Value = max(5,min(100,snap.boundarySpread_percent)); end
        if isfield(snap,'grainPlotMode') && any(strcmp(grainPlotModeDD.Items,snap.grainPlotMode)), grainPlotModeDD.Value = snap.grainPlotMode; end
        if isfield(snap,'perMineralSpreadTable') && isnumeric(snap.perMineralSpreadTable)
            if size(snap.perMineralSpreadTable,1) == numel(mineralNames)
                Dsnap = double(snap.perMineralSpreadTable);
                Dsnap(:,1) = max(5,min(200,Dsnap(:,1)));
                Dsnap(:,2) = max(5,min(100,Dsnap(:,2)));
                spreadTable.Data = Dsnap;
            end
        end
        if isfield(snap,'anisStrength_pct'), slAnis.Value = snap.anisStrength_pct; end
        if isfield(snap,'angle_deg'), edAngle.Value = snap.angle_deg; end
        if isfield(snap,'fabric') && any(strcmp(fabricDD.Items,snap.fabric)), fabricDD.Value = snap.fabric; end
        if isfield(snap,'shapeModel') && any(strcmp(shapeModelDD.Items,snap.shapeModel)), shapeModelDD.Value = snap.shapeModel; end
        if isfield(snap,'ARM_bias_uT'), edBias.Value = snap.ARM_bias_uT; end
        if isfield(snap,'ARM_AF_peak_mT'), edArmPeak.Value = snap.ARM_AF_peak_mT; end
        if isfield(snap,'MT_field_mT'), edMTField.Value = snap.MT_field_mT; end
        if isfield(snap,'goethiteAlteration'), ckGoethite.Value = logical(snap.goethiteAlteration); end
        if isfield(snap,'IRM_steps'), edIRMSteps.Value = snap.IRM_steps; end
        if isfield(snap,'backfield_steps'), edBackSteps.Value = snap.backfield_steps; end
        if isfield(snap,'ARM_steps'), edARMSteps.Value = snap.ARM_steps; end
        if isfield(snap,'AF_steps'), edAFSteps.Value = snap.AF_steps; end
        if isfield(snap,'Thermal_steps'), edThermalSteps.Value = snap.Thermal_steps; end
        if isfield(snap,'Lowrie_steps'), edLowrieSteps.Value = snap.Lowrie_steps; end
        if isfield(snap,'MT_highT_steps'), edMTSteps.Value = snap.MT_highT_steps; end
    end

    function deleteSelectedConfig()
        C = fig.UserData.savedConfigs;
        if isempty(C) || strcmp(savedDD.Value,'(none)')
            status.Text = 'No saved mixture selected.';
            return;
        end
        idx = find(strcmp({C.name},savedDD.Value),1);
        if isempty(idx), return; end
        deletedName = C(idx).name;
        C(idx) = [];
        fig.UserData.savedConfigs = C;
        refreshSavedConfigDropdown('(none)');
        status.Text = ['Deleted saved mixture: ' deletedName];
    end

    function refreshSavedConfigDropdown(selectedName)
        C = fig.UserData.savedConfigs;
        if isempty(C)
            savedDD.Items = {'(none)'};
            savedDD.Value = '(none)';
        else
            items = [{'(none)'} {C.name}];
            savedDD.Items = items;
            if nargin > 0 && any(strcmp(items,selectedName))
                savedDD.Value = selectedName;
            else
                savedDD.Value = items{end};
            end
        end
    end


    function exportScenarioFile()
        snap = currentScenarioSnapshot();
        defaultDir = preferredSessionFolder(fullfile('models','scenarios'),fullfile(appRoot(),'scenarios'));
        defaultName = ['LAMP_scenario_' datestr(now,'yyyymmdd_HHMMSS') '.mat'];
        [file,path] = uiputfile({'*.mat','MATLAB scenario file (*.mat)'}, ...
            'Save LAMP scenario for future sessions', fullfile(defaultDir,defaultName));
        if isequal(file,0)
            status.Text = 'Scenario file save cancelled.';
            return;
        end
        scenario = snap; %#ok<NASGU>
        save(fullfile(path,file),'scenario');
        status.Text = ['Scenario file saved: ' file];
    end

    function loadScenarioFile()
        defaultDir = preferredSessionFolder(fullfile('models','scenarios'),fullfile(appRoot(),'scenarios'));
        [file,path] = uigetfile({'*.mat','MATLAB scenario file (*.mat)'}, ...
            'Load LAMP scenario from previous session', defaultDir);
        if isequal(file,0)
            status.Text = 'Scenario file load cancelled.';
            return;
        end
        L = load(fullfile(path,file));
        if isfield(L,'scenario')
            pushHistory();
            restoreScenarioSnapshot(L.scenario);
            updateAll();
            status.Text = ['Scenario file loaded: ' file];
        else
            uialert(fig,'The selected MAT file does not contain a variable named scenario.','Scenario load failed');
            status.Text = 'Scenario file load failed: missing variable scenario.';
        end
    end

    function resetAll()
        pushHistory();
        setTitanoComposition('TM35');
        mixTable.Data = formatMixtureTable(mixData0);
        styleMixtureCompatibilityCells();
        fig.UserData.appliedMixData = mixTable.Data;
        clearMixtureLocks();
        presetDD.Value = 'Balanced sediment';
        basisDD.Value = 'Relative model %';
        slAnis.Value = 12;
        edAngle.Value = 20;
        fabricDD.Value = 'Mixed';
        shapeModelDD.Value = 'Ellipsoid ΔN';
        edBias.Value = 50;
        edArmPeak.Value = 100;
        edMTField.Value = 400;
        ckGoethite.Value = true;
        edIRMSteps.Value = stepListString(BirmDefault_mT);
        edBackSteps.Value = stepListString(abs(BbackDefault_mT));
        edARMSteps.Value = stepListString(AFDefault_mT);
        edAFSteps.Value = stepListString(AFDefault_mT);
        edThermalSteps.Value = stepListString(TdemagDefault_C);
        edLowrieSteps.Value = stepListString(TdemagDefault_C);
        edMTSteps.Value = '20:25:700';
        updateAll();
    end

    function applyPreset()
        pushHistory();
        data = mixData0;
        switch presetDD.Value
            case 'SP-rich/pedogenic'
                data(:,1) = [45 5 20 5 2 3 0 15 5]';
                data(:,3:9) = [ ...
                    45 25 20 5 5 0 0; 20 25 35 15 5 0 0; 60 25 10 5 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 10 25 40 20 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
            case 'SD/biogenic magnetite'
                data(:,1) = [70 3 5 3 0 4 0 10 5]';
                data(:,3:9) = repmat([5 75 15 3 2 0 0],9,1);
                data(4,3:9) = [0 0 0 0 90 10 0];
                data(5,3:9) = [0 0 0 0 95 5 0];
                data(7,3:9) = [0 75 15 3 7 0 0];
                data(8,3:9) = [0 0 0 0 0 100 0];
                data(9,3:9) = [0 0 0 0 0 0 100];
                data(:,10) = [4 3 3 4 2 4 2 2 1]';
            case 'Hard mineral rich'
                data(:,1) = [15 5 5 40 15 0 5 10 5]';
                data(:,3:9) = [ ...
                    0 20 40 30 10 0 0; 0 10 40 40 10 0 0; 20 30 35 10 5 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 0 20 40 30 10 0 0; ...
                    0 15 45 25 15 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
            case 'Paramagnetic clay rich'
                data(:,1) = [15 5 5 5 3 2 0 55 10]';
                data(:,3:9) = mixData0(:,3:9);
                data(8,3:9) = [0 0 0 0 0 100 0];
                data(9,3:9) = [0 0 0 0 0 0 100];
            case 'Iron sulfide rich'
                data(:,1) = [20 0 5 3 2 35 25 5 5]';
                data(:,3:9) = mixData0(:,3:9);
                data(6,3:9) = [0 30 45 15 10 0 0];
                data(7,3:9) = [0 25 45 20 10 0 0];
            case 'Marine clay + biogenic'
                data(:,1) = [15 2 3 2 1 2 0 45 30]';
                data(:,2) = [45 150 30 700 2000 100 500 4000 12000]';
                data(:,3:9) = [ ...
                    5 75 15 3 2 0 0; 0 20 50 25 5 0 0; 25 45 25 5 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 5 50 30 10 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [4 2 2 4 2 4 2 2 1]';
            case 'Marine silt-VF sand'
                data(:,1) = [18 12 3 4 2 1 0 20 40]';
                data(:,2) = [300 500 80 1200 3000 150 500 30000 70000]';
                data(:,3:9) = [ ...
                    0 10 45 40 5 0 0; 0 5 35 55 5 0 0; 10 25 45 20 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 0 30 45 20 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [3 2 2 4 2 3 2 2 1]';
            case 'Marine volcanic'
                data(:,1) = [30 30 8 5 2 0 0 20 5]';
                data(:,2) = [250 400 60 900 2000 120 500 15000 40000]';
                data(:,3:9) = [ ...
                    0 15 45 35 5 0 0; 0 10 45 40 5 0 0; 15 30 40 15 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 0 25 45 25 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [3 2 2 4 2 3 2 2 1]';
            case 'Marine granitoid'
                data(:,1) = [12 3 3 7 5 0 0 30 40]';
                data(:,2) = [220 350 60 1500 3500 120 500 25000 70000]';
                data(:,3:9) = [ ...
                    0 20 45 30 5 0 0; 0 10 40 45 5 0 0; 15 35 40 10 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 0 25 45 25 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [3 2 2 4 2 3 2 2 1]';
            case 'Fine glacial'
                data(:,1) = [32 18 5 4 2 0 0 24 15]';
                data(:,2) = [100 180 40 700 1800 120 500 5000 12000]';
                data(:,3:9) = [ ...
                    5 25 50 15 5 0 0; 0 15 55 25 5 0 0; 30 40 25 5 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 0 25 45 25 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [3 2 2 4 2 3 2 2 1]';
            case 'Glacimarine'
                data(:,1) = [22 12 4 4 2 1 0 35 20]';
                data(:,2) = [120 220 45 800 2200 110 500 7000 18000]';
                data(:,3:9) = [ ...
                    5 35 45 12 3 0 0; 0 15 50 30 5 0 0; 25 40 30 5 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 5 45 35 10 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [3 2 2 4 2 4 2 2 1]';
            case 'Hemipelagic'
                data(:,1) = [16 6 4 4 2 3 0 40 25]';
                data(:,2) = [75 180 35 800 2200 100 500 8000 18000]';
                data(:,3:9) = [ ...
                    5 55 30 7 3 0 0; 0 20 50 25 5 0 0; 25 45 25 5 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 5 50 30 10 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [4 2 2 4 2 4 2 2 1]';
            case 'Pelagic + biogenic'
                data(:,1) = [8 1 2 2 1 1 0 15 70]';
                data(:,2) = [45 120 25 700 2000 80 500 5000 12000]';
                data(:,3:9) = [ ...
                    5 80 12 1 2 0 0; 0 30 50 15 5 0 0; 25 55 15 5 0 0 0; ...
                    0 0 0 0 90 10 0; 0 0 0 0 95 5 0; 10 60 20 5 5 0 0; ...
                    0 20 50 20 10 0 0; 0 0 0 0 0 100 0; 0 0 0 0 0 0 100];
                data(:,10) = [4 2 2 4 2 4 2 2 1]';
        end
        if strcmp(basisDD.Value,'Magnetic fraction %')   % Preset weights are relative model (volume) %
            data = convertTableBasis(data,'Relative model %','Magnetic fraction %',NaN);
        end
        [data,compatNotes] = applyCompatibilityRules(data,true);
        mixTable.Data = sanitizeTable(data,true);
        styleMixtureCompatibilityCells();
        fig.UserData.appliedMixData = mixTable.Data;
        clearMixtureLocks();
        presetNote = presetDescription(presetDD.Value);
        if isempty(compatNotes)
            status.Text = ['Preset applied: ' presetNote];
            status.FontColor = [0.10 0.35 0.70];
        else
            status.Text = ['Preset cleaned for compatibility: ' strjoin(compatNotes,'; ') '. ' presetNote];
            status.FontColor = [0.75 0.10 0.10];
        end
        presetDD.Tooltip = [presetNote ' These are illustrative starting hypotheses, not calibrated facies definitions.'];
        maybeUpdateAll();
    end

    function txt = presetDescription(presetName)
        switch presetName
            case 'Balanced sediment'
                txt = 'mixed ferrimagnetic, hard, paramagnetic and diamagnetic baseline.';
            case 'SP-rich/pedogenic'
                txt = 'fine SP-rich magnetite/maghemite hypothesis for pedogenic enhancement.';
            case 'SD/biogenic magnetite'
                txt = 'stable SD-rich ferrimagnetic hypothesis with chain-like magnetite.';
            case 'Hard mineral rich'
                txt = 'hematite/goethite-rich high-coercivity hypothesis.';
            case 'Paramagnetic clay rich'
                txt = 'clay-rich paramagnetic background with dilute ferrimagnetic carriers.';
            case 'Iron sulfide rich'
                txt = 'greigite/pyrrhotite-rich sulfide hypothesis.';
            case 'Marine clay + biogenic'
                txt = 'clay/biogenic-rich marine endmember with dilute SD magnetite.';
            case 'Marine silt-VF sand'
                txt = 'silt to very-fine-sand marine endmember with coarser detrital ferrimagnets.';
            case 'Marine volcanic'
                txt = 'titanomagnetite-rich volcanic siliciclastic marine endmember.';
            case 'Marine granitoid'
                txt = 'quartz and paramagnetic-silicate-rich granitoid siliciclastic endmember.';
            case 'Fine glacial'
                txt = 'fine glacial-flour endmember with fresh magnetite/titanomagnetite.';
            case 'Glacimarine'
                txt = 'glacial detritus mixed with marine clay and biogenic dilution.';
            case 'Hemipelagic'
                txt = 'mixed terrigenous clay-silt and biogenic SD-magnetite endmember.';
            case 'Pelagic + biogenic'
                txt = 'carbonate/silica-rich pelagic endmember with very dilute SD magnetite.';
            otherwise
                txt = 'illustrative magnetic-mineral starting hypothesis.';
        end
    end

    function estimateDomainsFromSize()
        pushHistory();
        data = sanitizeTable(double(mixTable.Data),false);
        probs = estimateDomainProbabilitiesFromSize(data(:,2),getMineralSizeSpreadVector(),P,domainNames,getMineralBoundarySpreadVector());
        data(:,3:9) = probs;
        [data,compatNotes] = applyCompatibilityRules(data,true);
        mixTable.Data = sanitizeTable(data,true);
        styleMixtureCompatibilityCells();
        clearMixtureLocks();
        if isempty(compatNotes)
            status.Text = sprintf('Domains estimated from mineral-specific lognormal size distributions (mean size spread %.0f%%). Press Apply mixture to update all tabs.',mean(getMineralSizeSpreadVector()));
            status.FontColor = [0.75 0.35 0.05];
        else
            status.Text = ['Domains estimated from size; compatibility corrections applied: ' strjoin(compatNotes,'; ') '. Press Apply mixture.'];
            status.FontColor = [0.75 0.10 0.10];
        end
    end

    function updateActive()
        updateAll();
    end

    function updateAll()
        S = getMixtureState();
        fig.UserData.currentWarnings = S.warnings;
        fig.UserData.results.RunWarnings = warningsToTable(S.warnings);
        fig.UserData.results.InstrumentMetadata = instrumentRegistrySummaryTable(fig.UserData.instrumentRegistry);
        fig.UserData.results.MixtureMetadata = mixtureMetadataTable(S,P,domainNames);
        fig.UserData.results.MineralParameterLibrary = mineralParameterTable(P);
        fig.UserData.results.DomainSizeModel = domainSizeModelTable(S,P,domainNames);
        fig.UserData.results.ShapeModel = shapeModelTable(S);
        fig.UserData.results.ThermalMarkerLibrary = thermalMarkerLibrary();
        fig.UserData.results.NeelBrownBlocking = neelBrownBlockingTable(S,P);
        fig.UserData.results.CLGCoercivityComponents = clgCoercivityComponentTable(S,P,D);
        fig.UserData.results.MixtureAbsoluteProperties = absolutePropertiesTable(S);
        fig.UserData.results.WorkspaceContext = workspaceContextTable();
        updateSharedGraphics(S);
        updateGrainSize(S);
        updateContributions(S);
        updateSusceptibility(S);
        updateChiH(S);
        updateAMS(S);
        updateHysteresis(S);
        updateIRM(S);
        updateARM(S);
        updateAF(S);
        updateThermalDemag(S);
        updateFullChiT(S);
        updateMT(S);
        updateLowrie(S);
        updateFORC(S);
    end

    function S = getMixtureState(forceConcPct)
        % ForceConcPct (optional) overrides the magnetic-mineral
        % concentration (mass %) in the Magnetic fraction % basis; used by
        % the chi inverse helper (0 = matrix only, 100 = magnetic only).
        if nargin < 1, forceConcPct = []; end
        data = sanitizeTable(double(fig.UserData.appliedMixData),true);
        fig.UserData.appliedMixData = data;
        S.data = data;
        S.abundanceBasis = basisDD.Value;
        S.density_gcm3 = reshape([P.density_gcm3],[],1);
        S.isMagneticBasis = strcmp(S.abundanceBasis,'Magnetic fraction %');
        S.magConcKnown = true;
        if S.isMagneticBasis
            if ~isempty(forceConcPct)
                concUse = forceConcPct;
            elseif ckConcUnknown.Value
                concUse = 100; S.magConcKnown = false;   % magnetic fraction only
            else
                concUse = edConc.Value;
            end
            S.rawMineralPct = magneticToMassPct(data(:,1),concUse);
            [S.effectiveMineralPct,S.massPct,S.volumePct] = convertAbundanceBasis(S.rawMineralPct,S.density_gcm3,'Mass %');
            S.magConcPct = concUse;
        else
            S.rawMineralPct = data(:,1);
            [S.effectiveMineralPct,S.massPct,S.volumePct] = convertAbundanceBasis(S.rawMineralPct,S.density_gcm3,S.abundanceBasis);
            S.magConcPct = sum(S.massPct(1:7));
        end
        S.magRelMassPct = 100*S.massPct(1:7)./max(sum(S.massPct(1:7)),eps);
        S.minFrac = S.effectiveMineralPct./100;
        S.rhoMix_kgm3 = 1000*sum(S.minFrac(:).*S.density_gcm3(:));   % Volume fractions x density
        S.sizeNm = data(:,2);
        S.sizeCV_pct = edSizeCV.Value;
        S.sizeSpreadPct = getMineralSizeSpreadVector();
        S.boundarySpreadPct = getMineralBoundarySpreadVector();
        S.sizeDomainProbPct = estimateDomainProbabilitiesFromSize(S.sizeNm,S.sizeSpreadPct,P,domainNames,S.boundarySpreadPct);
        % Per-component coercivity. Each (mineral, domain)
        % population gets an effective grain size = geometric mean of its
        % size distribution (row lognormal x soft domain window, the same
        % distribution used by the thermal kernel). Bhalf follows the
        % continuous size law of coercivityFromSize; DP is per domain.
        % S.domFrac must exist first (domainSizeDistribution
        % uses it to choose between row sizes and domain-typical sizes).
        S.domFrac = data(:,3:9)./100;
        [S.BhalfDom,S.DPDom,S.dEffNm] = componentCoercivity(S);
        S.shapeID = round(data(:,10));
        S.domainPct = 100*sum(S.minFrac.*S.domFrac,1);
        S.shapeModel = shapeModelDD.Value;
        [S.shapeDeltaN,S.demagNmin,S.demagNmid,S.demagNmax,S.shapeAspectText] = shapeEllipsoidProperties(S.shapeID);
        if strcmp(S.shapeModel,'Ellipsoid ΔN')
            S.shapeAnis = S.shapeDeltaN;
            S.shapeHcMult = 1 + 0.50*S.shapeDeltaN;
            S.shapeArmMult = 1 + 0.35*S.shapeDeltaN;
        else
            S.shapeAnis = shapeAnisotropy(S.shapeID);
            S.shapeHcMult = 1 + 0.70*S.shapeAnis;
            S.shapeArmMult = 1 + 0.50*S.shapeAnis;
        end
        S.anisStrength = slAnis.Value/100;
        S.angleDeg = edAngle.Value;
        S.fabric = fabricDD.Value;
        S.orientationFactor = max(0.05,1 + S.anisStrength*cosd(2*S.angleDeg));
        S.bias_uT = edBias.Value;
        S.armPeak_mT = edArmPeak.Value;
        S.mtField_mT = edMTField.Value;
        S.goethiteAlteration = ckGoethite.Value;
        % Named reference conditions for Neel-Brown SP blocking.
        % These are fixed at the LAMP JR-6 spinner protocol values (room T,
        % ~100 s per measurement) and are not exposed as UI controls: the
        % JR-6 only measures remanence at room temperature, and no LAMP
        % experiment usefully varies the spinner measurement time. They are
        % kept as named state fields so that the callsites are
        % self-documenting and exported CSVs record the values used.
        S.tempC_ref  = 20;
        S.Tobs_s_ref = 100;
        % Derivative-smoothing controls exposed on the left
        % panel. halfWidth is user-editable; sigma follows halfWidth/3 as a
        % standard rule of thumb.
        S.smoothHalfWidth = max(3, min(40, round(edSmoothHW.Value)));
        S.smoothSigmaPts  = max(1, round(S.smoothHalfWidth / 3));
        % Pullaiah-nomogram thermal blocking. Tobs_thermal is
        % the hold time at peak T per demag step (TD-48 cycle, user-editable
        % on Tab 8). Tobs_geol is a representative geological timescale
        % (1e5 yr); fixed internally so the Pullaiah ratio in the results
        % box has a stable comparison target.
        try
            S.Tobs_thermal_s = 60*max(0.1, double(edTobsThermal.Value));   % Field in minutes
        catch
            S.Tobs_thermal_s = 50*60;
        end
        S.Tobs_geol_s = 1e5 * 365.25 * 24 * 3600;   % 100,000 years in seconds
        S.stableFrac = stableRemanenceFraction(S);
        S.Birm_mT = parseStepVector(edIRMSteps.Value,BirmDefault_mT,1,IR0.IM1030.pulse_mT_max,false);
        S.Bback_mT = -parseStepVector(edBackSteps.Value,abs(BbackDefault_mT),0,IR0.IM1030.pulse_mT_max,true);
        S.AFarm_mT = parseStepVector(edARMSteps.Value,AFDefault_mT,0,IR0.LDA5PAM1.AF_mT_peak_max,true);
        S.AFdemag_mT = parseStepVector(edAFSteps.Value,AFDefault_mT,0,IR0.LDA5PAM1.AF_mT_peak_max,true);
        S.Tdemag_C = parseStepVector(edThermalSteps.Value,TdemagDefault_C,20,IR0.TD48.temperature_C_max_nominal,false);
        S.LowrieTdemag_C = parseStepVector(edLowrieSteps.Value,TdemagDefault_C,20,IR0.TD48.temperature_C_max_nominal,false);
        S.Tmt_high_C = parseStepVector(edMTSteps.Value,Tmt_high_C,20,IR0.VFTB.temperature_C_max_electromagnet,false);
        S.domainNames = domainNames;
        S.mineralNames = mineralNames;
        S.warnings = validateSettings(S);
    end


    function W = validateSettings(S)
        IR = fig.UserData.instrumentRegistry;
        W = cell(0,1);
        W = [W; compatibilityWarnings(S.data)];
        if S.isMagneticBasis
            if S.magConcKnown
                W{end+1} = sprintf('Magnetic fraction %% basis: magnetic minerals = %.3g mass %% of the sample; rows 8-9 set the matrix split; values are per kg of sample.',S.magConcPct);
            else
                W{end+1} = 'Magnetic fraction % basis, concentration unknown: the model contains only the magnetic minerals (rows 8-9 unused); absolute values are per kg of magnetic minerals.';
            end
        elseif strcmp(S.abundanceBasis,'Mass %')
            W{end+1} = 'Mass % basis selected: model internally converts mineral mass fractions to effective volume fractions using library densities.';
        elseif strcmp(S.abundanceBasis,'Volume %')
            W{end+1} = 'Volume % basis selected: mineral fractions are treated as volume fractions for model weighting.';
        end
        W = [W; stepTextWarnings('IRM steps',edIRMSteps.Value,1,IR.IM1030.pulse_mT_max,'mT')];
        W = [W; stepTextWarnings('Backfield steps',edBackSteps.Value,0,IR.IM1030.pulse_mT_max,'mT')];
        if any(S.Birm_mT < IR.IM1030.pulse_mT_min)
            W{end+1} = sprintf('IRM steps below %.0f mT are below the range of the IM-10-30 (coil #1); use the VFTB, or weak pulses of the PAM1 (1-20 mT).',IR.IM1030.pulse_mT_min);
        end
        W = [W; stepTextWarnings('ARM/pARM AF steps',edARMSteps.Value,0,IR.LDA5PAM1.AF_mT_peak_max,'mT')];
        W = [W; stepTextWarnings('AF demag steps',edAFSteps.Value,0,IR.LDA5PAM1.AF_mT_peak_max,'mT')];
        W = [W; stepTextWarnings('Thermal demag steps',edThermalSteps.Value,20,IR.TD48.temperature_C_max_nominal,'deg C')];
        W = [W; stepTextWarnings('Lowrie thermal steps',edLowrieSteps.Value,20,IR.TD48.temperature_C_max_nominal,'deg C')];
        W = [W; stepTextWarnings('VFTB M(T) high-T steps',edMTSteps.Value,20,IR.VFTB.temperature_C_max_electromagnet,'deg C')];

        if S.bias_uT > IR.LDA5PAM1.ARM_DC_uT_max
            W{end+1} = sprintf('ARM bias %.1f uT exceeds LDA5/PAM1 maximum %.1f uT.',S.bias_uT,IR.LDA5PAM1.ARM_DC_uT_max);
        elseif S.bias_uT > IR.LDA5PAM1.ARM_DC_uT_recommended_linear_max
            W{end+1} = sprintf('ARM bias %.1f uT is within the PAM1 limit but may exceed a conservative weak-field linear range.',S.bias_uT);
        end
        if S.armPeak_mT > IR.LDA5PAM1.AF_mT_peak_max
            W{end+1} = sprintf('ARM peak %.1f mT exceeds LDA5 AF maximum %.1f mT.',S.armPeak_mT,IR.LDA5PAM1.AF_mT_peak_max);
        end
        if S.mtField_mT > IR.VFTB.field_mT_max_electromagnet
            W{end+1} = sprintf('M(T) field %.1f mT exceeds the LAMP VFTB electromagnet maximum %.1f mT.',S.mtField_mT,IR.VFTB.field_mT_max_electromagnet);
        end
        if max(S.Birm_mT) < 0.95*IR.IM1030.pulse_mT_max && S.domainPct(5) > 15
            W{end+1} = 'IRM maximum is below the IM-10-30 practical maximum while hard components are abundant; high-coercivity remanence may be under-resolved.';
        end
        if max(S.AFdemag_mT) < 0.95*IR.LDA5PAM1.AF_mT_peak_max && S.domainPct(5) > 15
            W{end+1} = 'AF demag maximum is below LDA5 maximum and hard components are abundant; residual high-coercivity remanence may persist.';
        end
        if max(S.Tdemag_C) < 650 && S.domainPct(5) > 10
            W{end+1} = 'Thermal demag maximum is below the high-temperature hematite/goethite reference interval while hard components are present.';
        end
        if isfield(S,'sizeSpreadPct') && any(S.sizeSpreadPct < 10 | S.sizeSpreadPct > 100)
            W{end+1} = sprintf('One or more mineral size spread values are outside the usual demonstration range (10-100%%); domain-from-size estimates may be extreme.');
        end
        if isfield(S,'boundarySpreadPct') && any(S.boundarySpreadPct < 5 | S.boundarySpreadPct > 100)
            W{end+1} = sprintf('One or more domain-boundary spread values are outside the allowed display range (5-100%%); values are clipped for stable visualization.');
        end
        if S.domainPct(6) > 50
            W{end+1} = 'Paramagnetic components dominate; normalized ferrimagnetic/remanence proxies may be strongly diluted.';
        end
        if S.domainPct(7) > 50
            W{end+1} = 'Diamagnetic components dominate; signed/normalized susceptibility curves may be difficult to interpret.';
        end
        W = W(:);
    end

    function W = stepTextWarnings(label,txt,minVal,maxVal,unitLabel)
        raw = char(string(txt));
        tokens = regexp(raw,'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?','match');
        W = {};
        if isempty(tokens)
            W{end+1} = sprintf('%s: no numeric steps found; default values were used.',label);
            return;
        end
        vals = abs(str2double(tokens(:)));
        vals = vals(isfinite(vals));
        if any(vals < minVal | vals > maxVal)
            W{end+1} = sprintf('%s: entries outside %.3g-%.3g %s were ignored by the parser.',label,minVal,maxVal,unitLabel);
        end
        kept = vals(vals >= minVal & vals <= maxVal);
        if numel(unique(kept)) < 3
            W{end+1} = sprintf('%s: fewer than 3 valid treatment steps; curve/derivative interpretation will be weak.',label);
        end
        W = W(:);
    end

    function data = sanitizeTable(data,doNormalize)
        if isempty(data) || size(data,2) ~= 10 || size(data,1) ~= numel(mineralNames)
            data = mixData0;
        end
        data(~isfinite(data)) = 0;
        data(:,1) = max(data(:,1),0);
        data(:,2) = max(round(data(:,2)),1);
        data(:,3:9) = max(data(:,3:9),0);
        data(:,10) = min(max(round(data(:,10)),1),4);
        if doNormalize
            data = normalizeTableWithLocks(data,false);
        end
        data = formatMixtureTable(data);
    end

    function data = formatMixtureTable(data)
        % Keep the table visually readable as integer percentages/values.
        % The mineral % column keeps 3 decimals (0.001 % =
        % 10 ppm) so realistic sediment concentrations (e.g. 0.05 wt%
        % magnetite) can be entered.
        data(:,1) = round(data(:,1)*1000)/1000;
        data(:,2) = round(data(:,2));
        data(:,3:9) = round(data(:,3:9));
        data(:,10) = min(max(round(data(:,10)),1),4);
    end

    function clearMixtureLocks()
        fig.UserData.editedMineralRows = false(size(mixData0,1),1);
        fig.UserData.editedComponentCols = false(size(mixData0,1),7);
    end

    function data = normalizeTableWithLocks(data,useCurrentLocks)
        if nargin < 2, useCurrentLocks = true; end
        data = sanitizeTableNoNormalize(data);
        if useCurrentLocks
            lockedMinerals = fig.UserData.editedMineralRows;
            lockedComponents = fig.UserData.editedComponentCols;
        else
            lockedMinerals = false(size(data,1),1);
            lockedComponents = false(size(data,1),7);
        end
        if strcmp(basisDD.Value,'Magnetic fraction %')   % Two groups, each to 100
            data(1:7,1) = normalizePctVectorLocked(data(1:7,1),lockedMinerals(1:7),mixData0Mag(1:7,1));
            data(8:9,1) = normalizePctVectorLocked(data(8:9,1),lockedMinerals(8:9),mixData0Mag(8:9,1));
        else
            data(:,1) = normalizePctVectorLocked(data(:,1),lockedMinerals,mixData0(:,1));
        end
        for rr = 1:size(data,1)
            data(rr,3:9) = normalizePctVectorLocked(data(rr,3:9),lockedComponents(rr,:),mixData0(rr,3:9));
        end
        data = formatMixtureTable(data);
    end

    function data = sanitizeTableNoNormalize(data)
        if isempty(data) || size(data,2) ~= 10 || size(data,1) ~= numel(mineralNames)
            data = mixData0;
        end
        data(~isfinite(data)) = 0;
        data(:,1) = max(data(:,1),0);
        data(:,2) = max(round(data(:,2)),1);
        data(:,3:9) = max(data(:,3:9),0);
        data(:,10) = min(max(round(data(:,10)),1),4);
    end

    function vout = normalizePctVectorLocked(v,locked,defaultV)
        v = double(v(:))';
        locked = logical(locked(:))';
        defaultV = double(defaultV(:))';
        v(~isfinite(v)) = 0;
        v = max(v,0);
        if numel(locked) ~= numel(v), locked = false(size(v)); end
        if ~any(v > 0)
            v = defaultV;
        end
        fixedSum = sum(v(locked));
        vout = zeros(size(v));
        if fixedSum >= 100
            if fixedSum > 0
                vout(locked) = 100*v(locked)./fixedSum;
            end
        else
            vout(locked) = v(locked);
            remaining = 100 - fixedSum;
            free = ~locked;
            if any(free)
                base = v(free);
                if sum(base) <= 0
                    base = defaultV(free);
                end
                if sum(base) <= 0
                    base = ones(size(base));
                end
                vout(free) = remaining*base./sum(base);
            elseif sum(vout) > 0
                vout = 100*vout./sum(vout);
            end
        end
        vout = roundPctTo100(vout);
    end

    function v = roundPctTo100(v)
        v = max(v(:)',0);
        if sum(v) <= 0
            v = zeros(size(v));
            if ~isempty(v), v(1) = 100; end
            return;
        end
        raw = 100*v./sum(v);
        base = floor(raw);
        rem = raw - base;
        delta = 100 - sum(base);
        [~,ord] = sort(rem,'descend');
        v = base;
        if delta > 0
            v(ord(1:min(delta,numel(v)))) = v(ord(1:min(delta,numel(v)))) + 1;
        elseif delta < 0
            [~,ord2] = sort(rem,'ascend');
            take = min(-delta,numel(v));
            for kk = 1:take
                if v(ord2(kk)) > 0, v(ord2(kk)) = v(ord2(kk)) - 1; end
            end
        end
    end


    function probPct = estimateDomainProbabilitiesFromSize(sizeNm,sizeSpreadPct,Plib,domNames,boundarySpreadPct)
        % Mineral-specific first-guess domain probabilities from a lognormal
        % grain-size distribution. sizeNm is treated as the distribution
        % median/central size entered by the user. sizeSpreadPct can be scalar or
        % per-mineral. boundarySpreadPct controls soft boundary width. The
        % probabilities are not definitive domain-state classifications.
        n = numel(Plib);
        probPct = zeros(n,numel(domNames));
        if nargin < 5 || isempty(boundarySpreadPct)
            boundarySpreadPct = sizeSpreadPct;
        end
        if isscalar(sizeSpreadPct), sizeSpreadPct = repmat(sizeSpreadPct,n,1); end
        if isscalar(boundarySpreadPct), boundarySpreadPct = repmat(boundarySpreadPct,n,1); end
        sizeSpreadPct = sizeSpreadPct(:); boundarySpreadPct = boundarySpreadPct(:);
        for ii = 1:n
            probPct(ii,:) = domainProbOneMineral(Plib(ii),sizeNm(ii),sizeSpreadPct(ii),domNames,boundarySpreadPct(ii));
        end
        probPct = roundRowsTo100(probPct);
    end

    function pct = domainProbOneMineral(propStruct,medianNm,sizeSpreadPct,domNames,boundarySpreadPct)
        % Integrate a lognormal grain-size distribution through soft,
        % mineral-specific domain-boundary curves. The returned values are
        % first-guess probabilities for teaching/planning, not measured
        % domain-state fractions.
        medianNm = max(double(medianNm),1);
        x = logspace(log10(max(0.5,medianNm/100)),log10(max(1e5,medianNm*100)),800)';
        if nargin < 5 || isempty(boundarySpreadPct), boundarySpreadPct = sizeSpreadPct; end
        pdf = lognormalPDFnm(x,medianNm,sizeSpreadPct);
        C = domainMembershipCurves(propStruct,x,boundarySpreadPct,domNames);
        denom = max(trapz(x,pdf),eps);
        vals = zeros(1,numel(domNames));
        for jj = 1:numel(domNames)
            vals(jj) = trapz(x,pdf.*C(:,jj))./denom;
        end
        vals(~isfinite(vals)) = 0;
        if sum(vals) <= 0
            allowed = logical(propStruct.allowedDomains(:))';
            vals(allowed) = 1;
        end
        pct = roundPctTo100(100*vals./max(sum(vals),eps));
    end

    function C = domainMembershipCurves(propStruct,xNm,sizeSpreadPct,domNames)
        xNm = max(xNm(:),1e-6);
        C = zeros(numel(xNm),numel(domNames));
        allowed = logical(propStruct.allowedDomains(:))';
        name = lower(propStruct.name);
        sigmaB = boundarySigmaLog(sizeSpreadPct);

        if strcmpi(propStruct.magClass,'paramagnetic')
            C(:,strcmp(domNames,'Para')) = 1;
        elseif strcmpi(propStruct.magClass,'diamagnetic')
            C(:,strcmp(domNames,'Dia')) = 1;
        elseif contains(name,'hematite')
            % SP below the SP/SD threshold (27.5 nm, Jiang et
            % al. 2014), SD-like "Hard" above; 10 % induced (Para) part.
            thr = domainThresholdsNm(propStruct.name);
            s1 = softStepLogSize(xNm,thr(1),sigmaB);
            C(:,strcmp(domNames,'SP'))   = 0.90*(1 - s1);
            C(:,strcmp(domNames,'Hard')) = 0.90*s1;
            C(:,strcmp(domNames,'Para')) = 0.10;
        elseif contains(name,'goethite')
            % SP below the SP/SD threshold (Jiang et al. 2026)
            thr = domainThresholdsNm(propStruct.name);
            s1 = softStepLogSize(xNm,thr(1),sigmaB);
            C(:,strcmp(domNames,'SP'))   = 0.95*(1 - s1);
            C(:,strcmp(domNames,'Hard')) = 0.95*s1;
            C(:,strcmp(domNames,'Para')) = 0.05;
        else
            thr = domainThresholdsNm(propStruct.name);
            s1 = softStepLogSize(xNm,thr(1),sigmaB);
            s2 = softStepLogSize(xNm,thr(2),sigmaB);
            s3 = softStepLogSize(xNm,thr(3),sigmaB);
            sp  = 1 - s1;
            sd  = s1 .* (1 - s2);
            psd = s2 .* (1 - s3);
            md  = s3;
            hardBase = 0.05;
            if contains(name,'greigite') || contains(name,'pyrrhotite')
                hardBase = 0.10;
            elseif contains(name,'maghemite')
                hardBase = 0.03;
            end
            ferri = 1 - hardBase;
            C(:,strcmp(domNames,'SP')) = ferri*sp;
            C(:,strcmp(domNames,'SD')) = ferri*sd;
            C(:,strcmp(domNames,'PSD')) = ferri*psd;
            C(:,strcmp(domNames,'MD')) = ferri*md;
            C(:,strcmp(domNames,'Hard')) = hardBase;
        end
        C(:,~allowed) = 0;
        rowSum = sum(C,2);
        bad = rowSum <= 0;
        if any(bad) && any(allowed)
            C(bad,allowed) = 1/sum(allowed);
            rowSum = sum(C,2);
        end
        C = C./max(rowSum,eps);
    end

    function y = softStepLogSize(xNm,boundaryNm,sigmaLogB)
        boundaryNm = max(boundaryNm,1e-9);
        z = (log(xNm)-log(boundaryNm))./max(sigmaLogB,0.05);
        y = 1./(1+exp(-z));
    end

    function s = boundarySigmaLog(sizeSpreadPct)
        % Soft transition width in log-size units. It is linked to Size
        % spread but kept broad enough to avoid false sharp classifications.
        cv = max(double(sizeSpreadPct)/100,0.01);
        s = 0.75*sqrt(log(1+cv.^2));
        s = min(max(s,0.08),0.60);
    end

    function thr = domainThresholdsNm(mineralName)
        % Approximate mineral-specific transition ranges used only as a first
        % teaching/planning approximation. They are intentionally broad and
        % will later be replaced by a fully cited editable parameter table.
        nm = lower(mineralName);
        if contains(nm,'hematite')
            thr = 27.5;   % SP/SD threshold of pure hematite (Jiang et al. 2014)
        elseif contains(nm,'goethite')
            % Rods 100-120 nm long, 30-40 nm wide (Jiang et
            % al. 2026) = 59 nm equivalent-volume sphere (35 x 110 nm cylinder)
            thr = 58.7;
        elseif contains(nm,'titanomagnetite')
            thr = P(2).thrNm;   % From the composition
        elseif contains(nm,'maghemite')
            thr = [25 80 800];   % SP/SD 20 -> 25 nm, consistent with Keff 13 kJ/m3
        elseif contains(nm,'greigite')
            thr = [35 150 1000];
        elseif contains(nm,'pyrrhotite')
            thr = [20 200 2000]; % SD starts at 20 nm (blocking size for Keff 20 kJ/m3); SP itself is removed by compatibility rules.
        else
            thr = [30 100 1000]; % magnetite-equivalent default for ferrimagnetic oxides.
        end
        thr = max(thr,1);
    end


    function pdf = lognormalPDFnm(xNm,medianNm,sizeSpreadPct)
        [~,~,muLog,sigmaLog] = lognormalStatsFromMedianSpread(medianNm,sizeSpreadPct);
        xNm = max(xNm(:),eps);
        pdf = exp(-((log(xNm)-muLog).^2)./(2*sigmaLog.^2))./(xNm.*sigmaLog.*sqrt(2*pi));
        pdf(~isfinite(pdf)) = 0;
    end

    function [meanNm,sdNm,muLog,sigmaLog] = lognormalStatsFromMedianSpread(medianNm,sizeSpreadPct)
        medianNm = max(double(medianNm),1);
        cv = max(double(sizeSpreadPct)/100,0.001);
        sigmaLog = sqrt(log(1 + cv.^2));
        muLog = log(medianNm);
        meanNm = exp(muLog + 0.5*sigmaLog.^2);
        varNm = (exp(sigmaLog.^2)-1).*exp(2*muLog + sigmaLog.^2);
        sdNm = sqrt(max(varNm,0));
    end

    function [dens,statsT] = grainSizeDistributions(S,xNm)
        n = numel(P);
        mineralDens = zeros(numel(xNm),n);
        meanNm = zeros(n,1); sdNm = zeros(n,1); medianNm = S.sizeNm(:);
        weights = S.effectiveMineralPct(:);
        weights(~isfinite(weights) | weights < 0) = 0;
        if sum(weights) > 0
            weights = weights./sum(weights);
        else
            weights = ones(n,1)./n;
        end
        for ii = 1:n
            pdf_i = lognormalPDFnm(xNm,S.sizeNm(ii),S.sizeSpreadPct(ii));
            area_i = max(trapz(xNm,pdf_i),eps);
            pdf_i = pdf_i./area_i;  % area-normalized PDF; area contribution equals mineral fraction
            mineralDens(:,ii) = weights(ii).*pdf_i;
            [meanNm(ii),sdNm(ii)] = lognormalStatsFromMedianSpread(S.sizeNm(ii),S.sizeSpreadPct(ii));
        end
        dens = struct();
        dens.Composite = sum(mineralDens,2);
        dens.Mineral = struct();
        validNames = matlab.lang.makeValidName(mineralNames);
        for ii = 1:n
            dens.Mineral.(validNames{ii}) = mineralDens(:,ii);
        end
        compDen = dens.Composite;
        denom = max(trapz(xNm,compDen),eps);
        compMean = trapz(xNm,xNm.*compDen)./denom;
        compStd = sqrt(max(trapz(xNm,(xNm-compMean).^2.*compDen)./denom,0));
        Mineral = ["Composite"; string(mineralNames(:))];
        Median_nm = [NaN; medianNm];
        Mean_nm = [compMean; meanNm];
        Std_nm = [compStd; sdNm];
        Size_spread_percent = [mean(S.sizeSpreadPct); S.sizeSpreadPct(:)];
        Weight_percent = [100; 100*weights(:)];
        Note = strings(n+1,1);
        Note(1) = "Composite mixture distribution, weighted by effective model abundance.";
        Note(2:end) = "Mineral lognormal distribution; table size is median.";
        statsT = table(Mineral,Weight_percent,Median_nm,Mean_nm,Std_nm,Size_spread_percent,Note);
    end

    function T = grainSizeDistributionTable(xNm,dens)
        T = table(xNm(:),dens.Composite(:),'VariableNames',{'Size_nm','Composite_weighted_density'});
        fields = fieldnames(dens.Mineral);
        for ii = 1:numel(fields)
            T.(fields{ii}) = dens.Mineral.(fields{ii})(:);
        end
    end

    function T = grainDomainProfilesTable(xNm,Cdom,domNames,mineralName)
        T = table(xNm(:),'VariableNames',{'Size_nm'});
        for jj = 1:numel(domNames)
            T.([domNames{jj} '_prob_percent']) = 100*Cdom(:,jj);
        end
        T.Mineral = repmat(string(mineralName),height(T),1);
        T.Note = repmat("Soft boundary curves for selected mineral; not measured domain fractions.",height(T),1);
    end

    function M = roundRowsTo100(M)
        for rr = 1:size(M,1)
            M(rr,:) = roundPctTo100(M(rr,:));
        end
    end

    function T = domainSizeModelTable(S,Plib,domNames)
        n = numel(Plib);
        names = string({Plib.name})';
        magClass = string({Plib.magClass})';
        sizeNm = S.sizeNm(:);
        sizeSpread = S.sizeSpreadPct(:);
        boundarySpread = S.boundarySpreadPct(:);
        sizeMean = zeros(n,1); sizeStd = zeros(n,1);
        for ii = 1:n
            [sizeMean(ii),sizeStd(ii)] = lognormalStatsFromMedianSpread(S.sizeNm(ii),S.sizeSpreadPct(ii));
        end
        prob = S.sizeDomainProbPct;
        T = table(names,magClass,sizeNm,sizeMean,sizeStd,sizeSpread,boundarySpread, ...
            'VariableNames',{'Mineral','Magnetic_class','Size_median_nm','Size_mean_nm','Size_std_nm','Size_spread_percent','Boundary_spread_percent'});
        for jj = 1:numel(domNames)
            T.([domNames{jj} '_prob_percent']) = prob(:,jj);
        end
        note = strings(n,1);
        note(:) = "Mineral-specific lognormal first-guess with soft probabilistic domain boundaries; not a definitive domain-state classification.";
        T.Note = note;
    end

    function [effPct,massPct,volPct] = convertAbundanceBasis(rawPct,density,basisName)
        rawPct = double(rawPct(:));
        density = double(density(:));
        density(~isfinite(density) | density <= 0) = 1;
        rawPct(~isfinite(rawPct) | rawPct < 0) = 0;
        if sum(rawPct) <= 0
            rawPct(:) = 100/numel(rawPct);
        end
        rawPct = 100*rawPct./sum(rawPct);
        switch char(string(basisName))
            case 'Mass %'
                massPct = rawPct;
                volRaw = rawPct./density;
                volPct = 100*volRaw./max(sum(volRaw),eps);
                effPct = volPct;
            case 'Volume %'
                volPct = rawPct;
                massRaw = rawPct.*density;
                massPct = 100*massRaw./max(sum(massRaw),eps);
                effPct = volPct;
            otherwise
                effPct = rawPct;
                volPct = rawPct;
                massRaw = rawPct.*density;
                massPct = 100*massRaw./max(sum(massRaw),eps);
        end
    end

    function [data,notes] = applyCompatibilityRules(data,doCorrect)
        % Enforce mineral/domain compatibility. Incompatible component
        % percentages are not redistributed as if they were valid entries;
        % they are reset to the mineral's compatible default pattern.
        % This is deliberately called by both Normalize table and Apply
        % mixture, so impossible combinations never propagate to the plots.
        if nargin < 2, doCorrect = true; end
        notes = {};
        data = sanitizeTableNoNormalize(data);
        for ii = 1:size(data,1)
            allowed = logical(P(ii).allowedDomains(:))';
            comp = double(data(ii,3:9));
            comp(~isfinite(comp) | comp < 0) = 0;
            bad = ~allowed & comp > 0;
            if any(bad)
                badNames = strjoin(domainNames(bad),', ');
                notes{end+1} = sprintf('%s: reset incompatible %s',P(ii).name,badNames); %#ok<AGROW>
                if doCorrect
                    % Remove forbidden entries.
                    comp(bad) = 0;
                    % Use allowed current values if the user supplied them;
                    % otherwise restore the allowed part of the baseline
                    % mineral/domain preset. This matches the percentage-table
                    % logic: forbidden fields return to sensible defaults.
                    if any(allowed)
                        if sum(comp(allowed)) <= 0
                            defaultComp = double(mixData0(ii,3:9));
                            comp(:) = 0;
                            comp(allowed) = defaultComp(allowed);
                            if sum(comp(allowed)) <= 0
                                comp(allowed) = 1;
                            end
                        end
                        comp(~allowed) = 0;
                        comp(allowed) = roundPctTo100(comp(allowed));
                    else
                        comp(:) = 0;
                    end
                    data(ii,3:9) = comp;
                    % Clear edit locks for incompatible cells so they do not
                    % remain "fixed" after being reset.
                    try
                        fig.UserData.editedComponentCols(ii,bad) = false;
                    catch
                    end
                end
            else
                % Even compatible rows should be exactly normalized on the
                % compatible subset, with forbidden cells held at zero.
                if doCorrect && any(allowed)
                    comp(~allowed) = 0;
                    if sum(comp(allowed)) <= 0
                        defaultComp = double(mixData0(ii,3:9));
                        comp(allowed) = defaultComp(allowed);
                        if sum(comp(allowed)) <= 0
                            comp(allowed) = 1;
                        end
                    end
                    comp(allowed) = roundPctTo100(comp(allowed));
                    data(ii,3:9) = comp;
                end
            end
        end
        data = formatMixtureTable(data);
    end

    function W = compatibilityWarnings(data)
        W = cell(0,1);
        for ii = 1:size(data,1)
            allowed = logical(P(ii).allowedDomains(:))';
            comp = double(data(ii,3:9));
            bad = ~allowed & comp > 0;
            if any(bad)
                badNames = strjoin(domainNames(bad),', ');
                W{end+1} = sprintf('%s has incompatible component(s): %s. Normalize table or Apply mixture resets them to compatible defaults.',P(ii).name,badNames); %#ok<AGROW>
            end
        end
        W = W(:);
    end

    function T = mixtureMetadataTable(S,Plib,domNames)
        n = numel(Plib);
        T = table();
        T.Mineral = S.mineralNames(:);
        T.TablePct = S.rawMineralPct(:);
        T.EffectiveModelPct = S.effectiveMineralPct(:);
        T.VolumePct_est = S.volumePct(:);
        T.MassPct_est = S.massPct(:);
        T.Density_g_cm3 = S.density_gcm3(:);
        T.AbundanceBasis = repmat({S.abundanceBasis},n,1);
        T.MagneticRelMassPct = [S.magRelMassPct(:); nan(n-7,1)];
        T.MagneticConc_massPct = repmat(S.magConcPct,n,1);
        T.MagneticConcKnown = repmat(S.magConcKnown,n,1);
        T.MagneticClass = {Plib.magClass}';
        T.CompatibleDomains = {Plib.compatibleDomainsText}';
        T.SizeMedian_nm = S.sizeNm(:);
        T.SizeSpread_percent = S.sizeSpreadPct(:);
        T.BoundarySpread_percent = S.boundarySpreadPct(:);
        T.ShapeID = S.shapeID(:);
        T.ShapeModel = repmat({S.shapeModel},n,1);
        T.ShapeDeltaN = S.shapeDeltaN(:);
        T.ShapeDemagNmin = S.demagNmin(:);
        T.ShapeDemagNmid = S.demagNmid(:);
        T.ShapeDemagNmax = S.demagNmax(:);
        T.ShapeAspectPreset = S.shapeAspectText(:);
        T.SizeMean_nm = zeros(n,1);
        T.SizeStd_nm = zeros(n,1);
        for ii = 1:n
            [T.SizeMean_nm(ii),T.SizeStd_nm(ii)] = lognormalStatsFromMedianSpread(S.sizeNm(ii),S.sizeSpreadPct(ii));
        end
        for jj = 1:numel(domNames)
            T.(matlab.lang.makeValidName([domNames{jj} '_pct'])) = S.data(:,jj+2);
        end
        for jj = 1:numel(domNames)
            T.(matlab.lang.makeValidName([domNames{jj} '_sizeModelPct'])) = S.sizeDomainProbPct(:,jj);
        end
    end

    function T = mineralParameterTable(Plib)
        n = numel(Plib);
        T = table();
        T.Mineral = {Plib.name}';
        T.MagneticClass = {Plib.magClass}';
        T.Density_g_cm3 = reshape([Plib.density_gcm3],[],1);
        T.CompatibleDomains = {Plib.compatibleDomainsText}';
        % Calibrated absolute properties (see Help > Minerals).
        T.Ms_kA_per_m = reshape([Plib.Ms_kAm],[],1);
        T.Ms_Am2_per_kg = reshape([Plib.Ms_Am2kg],[],1);
        T.chi_m3_per_kg = reshape([Plib.chi_m3kg],[],1);
        T.kappa_ref_SI = reshape([Plib.chiAmp],[],1);
        kd = reshape([Plib.kappaDom],5,[])'; mr = reshape([Plib.MrsMsDom],5,[])';
        bm = reshape([Plib.BhalfDomMult],5,[])'; dp = reshape([Plib.DPdom],5,[])';
        dn = {'SP','SD','PSD','MD','Hard'};
        for kk = 1:5
            T.(['kappa_SI_' dn{kk}]) = kd(:,kk);
        end
        for kk = 1:5
            T.(['MrsMs_' dn{kk}]) = mr(:,kk);
        end
        for kk = 1:5
            T.(['DP_' dn{kk}]) = dp(:,kk);
        end
        T.Bhalf_mT_reference = reshape([Plib.Bhalf],[],1);
        T.Bhalf_mult_SP = bm(:,1); T.Bhalf_mult_Hard = bm(:,5);
        T.CalibrationStatus = {Plib.calibrationStatus}';
        if isfield(Plib,'tmX'), T.Titanomagnetite_x = reshape([Plib.tmX],[],1); end
        if isfield(Plib,'Keff_kJm3')
            T.Keff_kJ_m3_default = reshape([Plib.Keff_kJm3],[],1);
            T.tau0_s_default = reshape([Plib.tau0_s],[],1);
        end
        if isfield(Plib,'Kexp_n')
            T.K_T_exponent_n_default = reshape([Plib.Kexp_n],[],1);
        end
        T.Tc_C_default = reshape([Plib.Tc],[],1);
        T.Tub_C_default = reshape([Plib.Tub],[],1);
        if isfield(Plib,'beta_bloch')
            T.Beta_bloch_default = reshape([Plib.beta_bloch],[],1);
        end
        if isfield(Plib,'d_ref_nm')
            T.d_ref_nm_default = reshape([Plib.d_ref_nm],[],1);
        end
        if isfield(Plib,'Hc_size_exponent')
            T.Hc_size_exponent_default = reshape([Plib.Hc_size_exponent],[],1);
        end
        T.VerweyAmp_default = reshape([Plib.VerweyAmp],[],1);
        T.MorinAmp_default = reshape([Plib.MorinAmp],[],1);
        T.AlterAmp_default = reshape([Plib.AlterAmp],[],1);
        T.Note = repmat({'Literature-calibrated Ms, chi, Mrs/Ms, Bhalf and DP (sources in Help > Minerals and References); Keff, alteration and Verwey/Morin amplitudes remain teaching values'},n,1);
    end

    function T = shapeModelTable(S)
        T = table();
        T.Mineral = S.mineralNames(:);
        T.ShapeID = S.shapeID(:);
        T.ShapeModel = repmat({S.shapeModel},numel(S.shapeID),1);
        T.AspectPreset = S.shapeAspectText(:);
        T.DemagNmin = S.demagNmin(:);
        T.DemagNmid = S.demagNmid(:);
        T.DemagNmax = S.demagNmax(:);
        T.DeltaN = S.shapeDeltaN(:);
        T.HcMultiplier = S.shapeHcMult(:);
        T.ARMmultiplier = S.shapeArmMult(:);
        T.Note = repmat({'Ellipsoid ΔN is a particle-shape proxy from ShapeID aspect-ratio presets; it is not a measured AMS fabric.'},numel(S.shapeID),1);
    end

    function T = neelBrownBlockingTable(S,Plib)
        % Reference conditions come from S (Tref, Tobs) so the
        % exported table matches the current runtime instead of assuming 20 C, 100 s.
        n = numel(Plib);
        tau = zeros(n,1); logTau = zeros(n,1); block = zeros(n,1);
        Keff = zeros(n,1); tau0 = zeros(n,1);
        Tref = S.tempC_ref; TobsRef = S.Tobs_s_ref;
        for jj = 1:n
            [tau(jj),logTau(jj),block(jj)] = neelBrownRelaxation(S.sizeNm(jj),Plib(jj),Tref,TobsRef);
            if isfield(Plib,'Keff_kJm3'), Keff(jj) = Plib(jj).Keff_kJm3; else, Keff(jj) = NaN; end
            if isfield(Plib,'tau0_s'), tau0(jj) = Plib(jj).tau0_s; else, tau0(jj) = NaN; end
        end
        tauCol = sprintf('tau_s_at_%.0fC', Tref);
        logCol = sprintf('log10_tau_s_at_%.0fC', Tref);
        T = table(S.mineralNames(:),S.sizeNm(:),Keff,tau0,tau,logTau,block, ...
            'VariableNames',{'Mineral','Size_nm','Keff_kJ_m3','tau0_s',tauCol,logCol,'SP_stable_remanence_factor'});
        % The columns above are for a grain of the ROW MEDIAN
        % size; the kernels use the size-distribution averages below.
        T.Stable_fraction_SP = S.stableFrac(:,1);
        T.Stable_fraction_SD = S.stableFrac(:,2);
        T.Stable_fraction_PSD = S.stableFrac(:,3);
        T.Stable_fraction_Hard = S.stableFrac(:,5);
        T.ReferenceTemperature_C = repmat(Tref,n,1);
        T.ObservationTime_s = repmat(TobsRef,n,1);
        T.Note = repmat({'Reference Tref and Tobs come from the current mixture state (S.tempC_ref, S.Tobs_s_ref); defaults match the LAMP JR-6 spinner protocol.'},n,1);
    end

    function T = clgCoercivityComponentTable(S,Plib,Dlib)
        Bsoft = 100; Bmed = 400; Bhard = fig.UserData.instrumentRegistry.IM1030.pulse_mT_max;
        rows = {};
        vals = [];
        for jj = 1:numel(Plib)
            for dd = 1:5
                frac = S.minFrac(jj)*S.domFrac(jj,dd);
                if frac <= 0, continue; end
                % Size-modulated coercivity multiplier.
                Bhalf = max(1,S.BhalfDom(jj,dd)*S.shapeHcMult(jj));
                DP = S.DPDom(jj,dd);
                fSoft = clgWindowFraction(0,Bsoft,Bhalf,DP);
                fMed = clgWindowFraction(Bsoft,Bmed,Bhalf,DP);
                fHard = clgWindowFraction(Bmed,Bhard,Bhalf,DP);
                fSat = clgCDF(Bhard,Bhalf,DP);
                [vSoft,vMed,vHard] = lowrieVectorFractions(Bhalf,DP,Bsoft,Bmed,Bhard);
                block = S.stableFrac(jj,dd);
                amp = frac*Plib(jj).Mamp*Plib(jj).MrsMsDom(dd)*block;   % Mrs in kA/m per unit volume fraction
                rows(end+1,:) = {Plib(jj).name,Dlib.names{dd}}; %#ok<AGROW>
                vals(end+1,:) = [frac,Bhalf,DP,fSoft,fMed,fHard,fSat,block,amp,vSoft,vMed,vHard]; %#ok<AGROW>
            end
        end
        if isempty(rows)
            T = table();
            return;
        end
        T = table(rows(:,1),rows(:,2),vals(:,1),vals(:,2),vals(:,3),vals(:,4),vals(:,5),vals(:,6),vals(:,7),vals(:,8),vals(:,9),vals(:,10),vals(:,11),vals(:,12), ...
            'VariableNames',{'Mineral','Domain','Model_fraction','CLG_Bhalf_mT','CLG_DP_log10','Lowrie_soft_0_100','Lowrie_medium_100_400','Lowrie_hard_400_2700','Fraction_saturated_at_2700','SP_stable_remanence_factor','Relative_remanence_amp', ...
            'Lowrie_vector_soft','Lowrie_vector_medium','Lowrie_vector_hard'});
        T.Note = repmat({'CLG cumulative log-Gaussian coercivity helper; Lowrie windows are fractional, not hard Bhalf bins.'},height(T),1);
    end

    function writeMixtureTextFile(mixName,data)
        try
            mixDir = preferredSessionFolder(fullfile('models','mixtures'),fullfile(appRoot(),'mixtures'));
            safeName = regexprep(char(mixName),'[^A-Za-z0-9_-]','_');
            fileName = sprintf('LAMP_%s_%s.txt',safeName,datestr(now,'yyyymmdd_HHMMSS'));
            density = reshape([P.density_gcm3],[],1);
            [effPct,massPct,volPct] = convertAbundanceBasis(data(:,1),density,basisDD.Value);
            T = array2table(data,'VariableNames',matlab.lang.makeValidName(colNames));
            T.Mineral = mineralNames(:);
            T.Density_g_cm3 = density;
            T.AbundanceBasis = repmat({basisDD.Value},height(T),1);
            T.EffectiveModelPct = effPct;
            T.MassPct_est = massPct;
            T.VolumePct_est = volPct;
            T.Titanomagnetite_x = reshape([P.tmX],[],1);
            T.MagneticClass = {P.magClass}';
            T.CompatibleDomains = {P.compatibleDomainsText}';
            T = movevars(T,{'Mineral','Density_g_cm3','AbundanceBasis','EffectiveModelPct'},'Before',1);
            writetable(T,fullfile(mixDir,fileName),'Delimiter','\t');
        catch ME
            warning('Could not write saved mixture text file: %s',ME.message);
        end
    end


    function updateGrainSize(S)
        xNm = logspace(0,5,520)';
        [dens,statsT] = grainSizeDistributions(S,xNm);

        % For plotting on a logarithmic x-axis, use density per log10(size)
        % interval: p(log10 d) = p(d) * d * ln(10). This makes visual area
        % more intuitive on a log-size axis while preserving the exported
        % per-nm densities for quantitative reuse.
        logFactor = xNm .* log(10);
        compLog = dens.Composite .* logFactor;
        fields = matlab.lang.makeValidName(mineralNames);
        mineralLog = zeros(numel(xNm),numel(fields));
        for ii = 1:numel(fields)
            mineralLog(:,ii) = dens.Mineral.(fields{ii}) .* logFactor;
        end
        included = find(S.effectiveMineralPct(:) > 0);
        if isempty(included)
            included = 1:numel(fields);
        end
        mode = 'Both';
        try
            mode = grainPlotModeDD.Value;
        catch
        end

        cla(axSizeDist); axSizeDist.XScale = 'log'; hold(axSizeDist,'on');
        scale = max(compLog);
        if scale <= 0 || ~isfinite(scale), scale = 1; end
        leg = {};

        switch mode
            case 'Weighted mixture'
                semilogx(axSizeDist,xNm,compLog./scale,'k','LineWidth',2.4);
                leg{end+1} = 'Composite mixture'; %#ok<AGROW>
                for kk = 1:numel(included)
                    ii = included(kk);
                    y = mineralLog(:,ii)./scale;
                    semilogx(axSizeDist,xNm,y,'--','LineWidth',1.0);
                    leg{end+1} = mineralNames{ii}; %#ok<AGROW>
                end
                ylabel(axSizeDist,'Weighted log-size density (relative)');

            case 'Individual normalized'
                semilogx(axSizeDist,xNm,compLog./scale,'k','LineWidth',2.4);
                leg{end+1} = 'Composite mixture'; %#ok<AGROW>
                for kk = 1:numel(included)
                    ii = included(kk);
                    y = mineralLog(:,ii);
                    y = y./max(max(y),eps);
                    semilogx(axSizeDist,xNm,y,'--','LineWidth',1.1);
                    leg{end+1} = [mineralNames{ii} ' (own max)']; %#ok<AGROW>
                end
                ylabel(axSizeDist,'Each mineral normalized to own maximum');

            case 'Stacked weighted'
                Y = mineralLog(:,included);
                yScale = max(sum(Y,2));
                if yScale <= 0 || ~isfinite(yScale), yScale = 1; end
                area(axSizeDist,xNm,Y./yScale,'LineStyle','none');
                axSizeDist.XScale = 'log';
                semilogx(axSizeDist,xNm,compLog./scale,'k','LineWidth',2.2);
                leg = [mineralNames(included); {'Composite outline'}];
                ylabel(axSizeDist,'Stacked weighted log-size density');

            otherwise % Both
                semilogx(axSizeDist,xNm,compLog./scale,'k','LineWidth',2.4);
                leg{end+1} = 'Composite mixture'; %#ok<AGROW>
                for kk = 1:numel(included)
                    ii = included(kk);
                    yW = mineralLog(:,ii)./scale;
                    h = semilogx(axSizeDist,xNm,yW,'--','LineWidth',1.0);
                    leg{end+1} = [mineralNames{ii} ' weighted']; %#ok<AGROW>
                    yI = mineralLog(:,ii)./max(max(mineralLog(:,ii)),eps);
                    semilogx(axSizeDist,xNm,yI,':','LineWidth',0.8,'Color',h.Color);
                    leg{end+1} = [mineralNames{ii} ' own max']; %#ok<AGROW>
                end
                ylabel(axSizeDist,{'Weighted + individual','normalized density'});
        end
        hold(axSizeDist,'off'); axSizeDist.XScale = 'log'; grid(axSizeDist,'on');
        xlabel(axSizeDist,'Grain size (nm)');
        title(axSizeDist,sprintf('Grain-size distributions | %s | mean size spread %.0f%%',mode,mean(S.sizeSpreadPct)));
        try
            legend(axSizeDist,leg,'Location','eastoutside','FontSize',8);
        catch
            legend(axSizeDist,'off');
        end

        if ~ismember(grainMineralDD.Value,mineralNames)
            grainMineralDD.Value = mineralNames{1};
        end
        selIdx = find(strcmp(mineralNames,grainMineralDD.Value),1,'first');
        if isempty(selIdx), selIdx = 1; end
        Cdom = domainMembershipCurves(P(selIdx),xNm,S.boundarySpreadPct(selIdx),domainNames);
        cla(axSizeDomain); axSizeDomain.XScale = 'log';
        semilogx(axSizeDomain,xNm,100*Cdom,'LineWidth',1.4); hold(axSizeDomain,'on');
        xline(axSizeDomain,S.sizeNm(selIdx),'-',sprintf('median %.0f nm',S.sizeNm(selIdx)),'LabelOrientation','horizontal');
        if any(P(selIdx).allowedDomains(1:4))
            thr = domainThresholdsNm(P(selIdx).name);
            for tt = 1:numel(thr)
                xline(axSizeDomain,thr(tt),':',sprintf('ref %.0f nm',thr(tt)),'LabelOrientation','aligned', ...
                    'LabelVerticalAlignment','bottom');
            end
        end
        hold(axSizeDomain,'off'); axSizeDomain.XScale = 'log'; grid(axSizeDomain,'on');
        xlabel(axSizeDomain,'Grain size (nm)');
        ylabel(axSizeDomain,{'Domain probability','at size (%)'});
        ylim(axSizeDomain,[0 120]); axSizeDomain.YTick = 0:20:100;   % Space for the median label
        title(axSizeDomain,sprintf('Soft domain-boundary curves for %s | boundary spread %.0f%%',P(selIdx).name,S.boundarySpreadPct(selIdx)));
        legend(axSizeDomain,domainNames,'Location','eastoutside');

        fig.UserData.results.GrainSizeDistribution = grainSizeDistributionTable(xNm,dens);
        fig.UserData.results.GrainSizeStats = statsT;
        fig.UserData.results.GrainDomainProfiles = grainDomainProfilesTable(xNm,Cdom,domainNames,P(selIdx).name);

        [~,domIdx] = max(S.domainPct);
        domName = domainNames{domIdx};
        compRow = find(strcmp(string(statsT.Mineral),'Composite'),1,'first');
        if isempty(compRow), compRow = 1; end
        compMeanNm = statsT.Mean_nm(compRow);
        compStdNm = statsT.Std_nm(compRow);
        incText = strjoin(arrayfun(@(ii)sprintf('%s %.0f%%',mineralNames{ii},S.effectiveMineralPct(ii)),included,'UniformOutput',false),'; ');
        setResults(resSize,{ ...
            magConcText(S), ...
            sprintf('Plot mode: %s',mode), ...
            sprintf('Included minerals: %s',incText), ...
            sprintf('Mean size spread: %.0f%% (spread = CV)',mean(S.sizeSpreadPct)), ...
            sprintf('%s size spread: %.0f%%; boundary spread: %.0f%%',P(selIdx).name,S.sizeSpreadPct(selIdx),S.boundarySpreadPct(selIdx)), ...
            'Distribution: lognormal; table size is median.', ...
            'Plot uses log-size density: p(log10 d)=p(d)*d*ln(10).', ...
            'In weighted mode, area reflects abundance; peak height also depends on spread.', ...
            sprintf('Composite mean: %.0f nm; std. dev.: %.0f nm',compMeanNm,compStdNm), ...
            sprintf('Dominant applied component: %s (%.0f%%)',domName,S.domainPct(domIdx)), ...
            sprintf('Shape model: %s; mean ΔN %.2f',S.shapeModel,mean(S.shapeDeltaN)), ...
            ['Domain plot mineral: ' P(selIdx).name], ...
            'Status: soft probabilistic boundaries; first-guess only'});
    end

    function updateSharedGraphics(S)
        cla(axPie);
        if S.isMagneticBasis   % The magnetic fraction itself
            pie(axPie,max(S.magRelMassPct,0),mineralNames(1:7));
            title(axPie,'Magnetic minerals (relative mass %)');
        else
            pie(axPie,S.effectiveMineralPct,mineralNames);
        end
        if S.isMagneticBasis
        elseif strcmp(S.abundanceBasis,'Relative model %')
            title(axPie,'Minerals');
        else
            title(axPie,['Model effective % (' S.abundanceBasis ')']);
        end
        axPie.YLim = [-1.25 1.45];   % Space between the labels and the title
        cla(axDom);
        bar(axDom,S.domainPct);
        axDom.XTick = 1:numel(domainNames);
        axDom.XTickLabel = domainNames;
        axDom.XTickLabelRotation = 35;
        ylabel(axDom,'Global %');
        ylim(axDom,[0 max(100,max(S.domainPct)*1.15)]);
        grid(axDom,'on');
        baseStatus = sprintf('%s | SP %.0f SD %.0f PSD %.0f MD %.0f Hard %.0f Para %.0f Dia %.0f %%',S.abundanceBasis,S.domainPct);
        if isfield(S,'warnings') && ~isempty(S.warnings)
            status.Text = sprintf('%s | %d registry warning(s)',baseStatus,numel(S.warnings));
            status.FontColor = [0.75 0.10 0.10];
        else
            status.Text = [baseStatus ' | registry OK'];
            status.FontColor = [0.10 0.45 0.10];
        end
    end

    function updateSusceptibility(S)
        [chiFreq,C] = modelFrequencyChi(S,freq_Hz);
        absP = absoluteMixtureProperties(S);
        fLF = fig.UserData.instrumentRegistry.MS2.MS2B_LF_Hz;
        fHF = fig.UserData.instrumentRegistry.MS2.MS2B_HF_Hz;
        klyFreq = fig.UserData.instrumentRegistry.KLY5.frequency_Hz;
        chiLF = interp1(freq_Hz,chiFreq,fLF,'linear','extrap');
        chiKLY = interp1(freq_Hz,chiFreq,klyFreq,'linear','extrap');
        chiHF = interp1(freq_Hz,chiFreq,fHF,'linear','extrap');
        chiFD_MS2 = 100*(chiLF-chiHF)./max(abs(chiLF),eps);
        dropLF_KLY = 100*(chiLF-chiKLY)./(max(abs(chiLF),eps)*log10(klyFreq/fLF));
        dropKLY_HF = 100*(chiKLY-chiHF)./(max(abs(chiKLY),eps)*log10(fHF/klyFreq));
        dispersionFlag = susceptibilityDispersionFlag(chiLF,chiKLY,chiHF,dropLF_KLY,dropKLY_HF);
        cla(axChiF);
        hMix = semilogx(axChiF,freq_Hz,chiFreq,'k','LineWidth',2); hold(axChiF,'on');
        hSP = semilogx(axChiF,freq_Hz,C.SP,'--');
        hFerri = semilogx(axChiF,freq_Hz,C.ferri,'--');
        hPara = semilogx(axChiF,freq_Hz,C.para,'--');
        hDia = semilogx(axChiF,freq_Hz,C.dia,'--');
        xline(axChiF,fLF,':','MS2 LF','HandleVisibility','off');
        xline(axChiF,fHF,':','MS2 HF','HandleVisibility','off');
        xline(axChiF,klyFreq,':','KLY-5','HandleVisibility','off');
        freqPts = [fLF klyFreq fHF];
        chiPts = [chiLF chiKLY chiHF];
        hInstrument = semilogx(axChiF,freqPts,chiPts,'ro','MarkerFaceColor','y','MarkerSize',6,'LineStyle','none');
        for qq = 1:numel(freqPts)
            text(axChiF,freqPts(qq),chiPts(qq),sprintf('  %.3f',chiPts(qq)), ...
                'FontSize',10,'Color',[0.45 0 0],'VerticalAlignment','bottom','FontWeight','bold');
        end
        legendHandles = [hMix hSP hFerri hPara hDia hInstrument];
        legendLabels = {'Mix','SP','stable ferri','para','dia','modeled instrument values'};
        resultLines = { ...
            sprintf('chi465 MS2 LF: %.3f rel.',chiLF); ...
            sprintf('chi1220 KLY-5: %.3f rel.',chiKLY); ...
            sprintf('chi4650 MS2 HF: %.3f rel.',chiHF); ...
            sprintf('chi_fd%% MS2 model: %.2f %%',chiFD_MS2); ...
            sprintf('Absolute LF: kappa = %.3g SI | chi = %.3g m3/kg',absP.kappaLF_SI,absP.chiLF_m3kg); ...
            sprintf('  (%s)',absP.basisNote); ...
            sprintf('drop 465->1220: %.2f %% per 10x f',dropLF_KLY); ...
            sprintf('drop 1220->4650: %.2f %% per 10x f',dropKLY_HF)};
        titleSuffix = '';

        A = fig.UserData.activeMeasuredChiF;
        if showMeasuredCB.Value && isstruct(A) && isfield(A,'active') && A.active && ~isempty(A.summary)
            mLF = tableNumericScalar(A.summary,'LF_mean'); mHF = tableNumericScalar(A.summary,'HF_mean');
            mLFsd = tableNumericScalar(A.summary,'LF_sd'); mHFsd = tableNumericScalar(A.summary,'HF_sd');
            mPct = tableNumericScalar(A.summary,'chi_fd_percent'); mPctSD = tableNumericScalar(A.summary,'chi_fd_percent_sd');
            mPctSE = tableNumericScalar(A.summary,'chi_fd_percent_se');
            if isfinite(mLF) && mLF ~= 0 && isfinite(mHF)
                scaleMeasured = chiLF/mLF;
                yMeasured = [mLF mHF]*scaleMeasured;
                eMeasured = abs(scaleMeasured)*[mLFsd mHFsd];
                eMeasured(~isfinite(eMeasured)) = 0;
                hMeasured = errorbar(axChiF,[fLF fHF],yMeasured,eMeasured,'s-', ...
                    'LineWidth',1.6,'MarkerSize',7,'MarkerFaceColor',[0.2 0.8 1.0]);
                legendHandles(end+1) = hMeasured; legendLabels{end+1} = 'measured mean +/- SD';
                if showRawReplicatesCB.Value && ~isempty(A.replicates)
                    bands = string(A.replicates.FrequencyBand);
                    rawValues = str2double(string(A.replicates.Value));
                    rawFreq = str2double(string(A.replicates.Frequency_Hz));
                    validRaw = isfinite(rawValues) & isfinite(rawFreq);
                    if any(validRaw)
                        hRaw = semilogx(axChiF,rawFreq(validRaw),rawValues(validRaw)*scaleMeasured,'.','MarkerSize',13);
                        legendHandles(end+1) = hRaw; legendLabels{end+1} = 'measured replicates';
                    end
                end
                modelRatio = chiHF/max(chiLF,eps); measuredRatio = mHF/mLF;
                comparison = table(string(A.datasetID),string(A.sampleCode),chiFD_MS2,mPct,mPct-chiFD_MS2, ...
                    modelRatio,measuredRatio,measuredRatio-modelRatio, ...
                    'VariableNames',{'DatasetID','SampleCode','Model_chi_fd_percent','Measured_chi_fd_percent', ...
                    'Measured_minus_model_chi_fd_percent','Model_HF_over_LF','Measured_HF_over_LF','Measured_minus_model_HF_over_LF'});
                fig.UserData.results.MeasuredMS2BActive = A.summary;
                fig.UserData.results.MeasuredMS2BReplicates = A.replicates;
                fig.UserData.results.ChiFrequencyModelDataComparison = comparison;
                unitText = tableTextScalar(A.summary,'InputUnit');
                basisText = tableTextScalar(A.summary,'MeasurementBasis');
                resultLines = [resultLines; { ...
                    sprintf('Measured sample: %s | dataset %s',A.sampleCode,A.datasetID); ...
                    sprintf('Measured LF: %.6g +/- %.3g SD %s (n=%g)',mLF,mLFsd,unitText,tableNumericScalar(A.summary,'LF_n')); ...
                    sprintf('Measured HF: %.6g +/- %.3g SD %s (n=%g)',mHF,mHFsd,unitText,tableNumericScalar(A.summary,'HF_n')); ...
                    sprintf('Measured chi_fd%%: %.3f +/- %.3f SD; propagated SE %.3f',mPct,mPctSD,mPctSE); ...
                    sprintf('Measured basis: %s',basisText); ...
                    sprintf('Measured-model chi_fd difference: %.3f percentage points',mPct-chiFD_MS2); ...
                    ['Measured QC: ' tableTextScalar(A.summary,'QCFlags')]}]; %#ok<AGROW>
                titleSuffix = sprintf(' | measured %s',A.sampleCode);
            end
        else
            fig.UserData.results.MeasuredMS2BActive = table();
            fig.UserData.results.MeasuredMS2BReplicates = table();
            fig.UserData.results.ChiFrequencyModelDataComparison = table();
        end

        hold(axChiF,'off'); grid(axChiF,'on');
        legend(axChiF,legendHandles,legendLabels,'Location','best');
        xlabel(axChiF,'Frequency (Hz)'); ylabel(axChiF,'Relative chi / LF-matched measured scale');
        ylim(axChiF,'auto'); yl = ylim(axChiF); ylim(axChiF,[yl(1) yl(1)+1.28*diff(yl)]);   % Space for the labels
        title(axChiF,sprintf('chi(f): MS2 %.0f/%.0f Hz + KLY-5 %.0f Hz | model chi_{fd}=%.2f%% | %s%s', ...
            fLF,fHF,klyFreq,chiFD_MS2,dispersionFlag,titleSuffix));

        vals = [interp1(freq_Hz,C.SP,fLF), interp1(freq_Hz,C.ferri,fLF), ...
            interp1(freq_Hz,C.para,fLF), interp1(freq_Hz,C.dia,fLF)];
        cla(axChiBar);
        bar(axChiBar,vals);
        axChiBar.XTick = 1:4;
        axChiBar.XTickLabel = {'SP','Stable ferri','Para','Dia'};
        ylabel(axChiBar,'Relative contribution');
        grid(axChiBar,'on');
        [labelY,labelSide,barLim] = barLabelLayout(vals);
        ylim(axChiBar,barLim);
        for kk = 1:numel(vals)
            text(axChiBar,kk,labelY(kk),sprintf('%.3f',vals(kk)),'HorizontalAlignment','center', ...
                'VerticalAlignment',labelSide{kk},'FontSize',10,'FontWeight','bold');
        end

        fig.UserData.results.Susceptibility = table(freq_Hz,chiFreq,C.SP,C.ferri,C.para,C.dia, ...
            'VariableNames',{'Frequency_Hz','chi_mix_rel','chi_SP','chi_stable_ferri','chi_para','chi_dia'});
        fig.UserData.results.SusceptibilitySummary = table(fLF,klyFreq,fHF,chiLF,chiKLY,chiHF,chiFD_MS2,dropLF_KLY,dropKLY_HF,string(dispersionFlag), ...
            'VariableNames',{'MS2_LF_Hz','KLY5_Hz','MS2_HF_Hz','chi_LF_rel','chi_KLY5_rel','chi_HF_rel','chi_fd_MS2_percent','drop_LF_to_KLY_percent_per_10x_frequency','drop_KLY_to_HF_percent_per_10x_frequency','dispersion_flag'});
        resultLines = [resultLines; { ...
            sprintf('LF components: SP %.3f | stable ferri %.3f | para %.3f | dia %.3f',vals(1),vals(2),vals(3),vals(4)); ...
            ['Dispersion shape: ' dispersionFlag]; ...
            'Interpretation: relaxing near-SP grains possible; mineral ID is non-unique.'; ...
            'Measured values are LF-matched for shape comparison; absolute calibration is not inferred.'}];
        setResults(resChi,resultLines);
    end

    function updateChiH(S)
        [chiField,MField,parts] = modelFieldChi(S,Hkly_Apm);
        cla(axChiH);
        chiHDeriv = gradient(chiField,Hkly_Apm);   % Signed dchi/dH
        chiHDerivNorm = chiHDeriv./max(max(abs(chiHDeriv)),eps);
        yyaxis(axChiH,'left');
        hMix = plot(axChiH,Hkly_Apm,chiField,'k','LineWidth',2); hold(axChiH,'on');
        hFerri = plot(axChiH,Hkly_Apm,parts.ferri,'--','Color',[0.00 0.45 0.74],'LineWidth',1.5);
        hSP = plot(axChiH,Hkly_Apm,parts.SP,'--','Color',[0.85 0.33 0.10],'LineWidth',1.5);
        hPara = plot(axChiH,Hkly_Apm,parts.para,'--','Color',[0.47 0.67 0.19],'LineWidth',1.5);
        hDia = plot(axChiH,Hkly_Apm,parts.dia,'--','Color',[0.49 0.18 0.56],'LineWidth',1.5);
        ylabel(axChiH,'Relative differential chi');
        yyaxis(axChiH,'right');
        hD = plot(axChiH,Hkly_Apm,chiHDerivNorm,'m-.','LineWidth',1.4);
        ylabel(axChiH,'Normalized dchi/dH');
        axChiH.YAxis(2).Color = [0.5 0 0.5];
        hold(axChiH,'off'); grid(axChiH,'on');
        legend(axChiH,[hMix hFerri hSP hPara hDia hD],{'Mix','SD-MD + Hard (Rayleigh)','SP (Langevin)','para','dia','norm dchi/dH'},'Location','best');
        xlabel(axChiH,'Applied field amplitude H (A/m)');
        xline(axChiH,30,':','30'); xline(axChiH,300,':','300');
        title(axChiH,'KLY-5 chi(H), 5-750 A/m | magenta = normalized dchi/dH of mix');

        lowComps = [parts.ferri(1), parts.SP(1), parts.para(1), parts.dia(1)];
        denomComps = sum(abs(lowComps));
        if denomComps <= eps, denomComps = 1; end
        compPct = 100*abs(lowComps)./denomComps;
        cla(axChiHNorm);
        bar(axChiHNorm,compPct);
        axChiHNorm.XTick = 1:4;
        axChiHNorm.XTickLabel = {'SD-MD + Hard','SP','Para','Dia'};
        ylabel(axChiHNorm,'Estimated low-field contribution (%)');
        title(axChiHNorm,'chi(H) component decomposition from low-field response');
        grid(axChiHNorm,'on');
        ylim(axChiHNorm,[0 max(100,1.15*max(compPct))]);
        for kk = 1:numel(compPct)
            text(axChiHNorm,kk,compPct(kk)+2,sprintf('%.0f%%',compPct(kk)), ...
                'HorizontalAlignment','center','FontSize',9);
        end

        fig.UserData.results.FieldDependentChi = table(Hkly_Apm,MField,chiField,chiHDeriv,chiHDerivNorm,parts.SP,parts.ferri,parts.para,parts.dia, ...
            'VariableNames',{'H_Aperm','M_mix_rel','chi_mix_rel','dchi_dH','dchi_dH_norm','chi_SP','chi_ferri','chi_para','chi_dia'});
        nonlin = 100*(chiField(end)-chiField(1))/max(abs(chiField(1)),eps);   % + = increase with field
        chi30 = interp1(Hkly_Apm,chiField,30); chi300 = interp1(Hkly_Apm,chiField,300);
        kHdMix = 100*(chi300 - chi30)/max(abs(chi300),eps);   % Hrouda et al. 2006; Clark 2016
        ferriPct = compPct(1); spPct = compPct(2); paraPct = compPct(3); diaPct = compPct(4);
        fig.UserData.results.FieldDependentChiSummary = table(chiField(1),chiField(end),nonlin,kHdMix,ferriPct,spPct,paraPct,diaPct, ...
            'VariableNames',{'chi_low_rel','chi_high_rel','chiH_change_percent','kHd_30_300_percent','ferri_pct','SP_pct','para_pct','dia_pct'});
        interpTxt = chiHInterpretation(kHdMix,spPct,paraPct,diaPct);
        setResults(resChiH,{ ...
            sprintf('kHd = [k(300)-k(30)]/k(300): %.2f %%',kHdMix), ...
            sprintf('chi(H) change 5 -> 750 A/m: %+.1f %% of low-field value',nonlin), ...
            sprintf('Low-field components: ferri %.0f%% | SP %.0f%% | para %.0f%% | dia %.0f%%',ferriPct,spPct,paraPct,diaPct), ...
            ['Interpretation: ' interpTxt], ...
            'Reference kHd (Clark 2016): magnetite <1 %; Ti-rich titanomagnetite ~20 %; pyrrhotite 4 % (30 um) to 45 % (250 um); large hematite crystals 62-73 %.', ...
            'Model: Rayleigh law for PSD/MD/Hard grains, Langevin for SP grains; SD, para and dia field-independent.'});
    end

    function updateAMS(S)
        [K1,K2,K3,Pj,Tshape,thetaDeg,chiTheta,amsInfo] = modelAMS(S);
        cla(axAMS1);
        plotAMSEllipsoid(axAMS1,K1,K2,K3);
        title(axAMS1,sprintf('AMS ellipsoid proxy | field-axis offset %.1f deg',S.angleDeg));

        cla(axAMS2);
        yyaxis(axAMS2,'left');
        bar(axAMS2,[K1 K2 K3]);
        axAMS2.XTick = 1:3;
        axAMS2.XTickLabel = {'K1','K2','K3'};
        ylabel(axAMS2,'Relative principal chi');
        yyaxis(axAMS2,'right');
        hold(axAMS2,'on');
        plot(axAMS2,1,Pj,'rs','MarkerFaceColor','r','MarkerSize',8);
        plot(axAMS2,2,Tshape,'kd','MarkerFaceColor',[0.6 0.6 0.6],'MarkerSize',8);
        hold(axAMS2,'off');
        axAMS2.YLim = [-1.2 max(1.5,Pj*1.1)];
        axAMS2.XLim = [0.4 3.6];
        ylabel(axAMS2,'Pj and T');
        legend(axAMS2,{'K axes','Pj','T'},'Location','best');
        grid(axAMS2,'on');
        title(axAMS2,sprintf('Pj = %.3f | T = %.2f | L = %.3f | F = %.3f',Pj,Tshape,K1/K2,K2/K3));

        fig.UserData.results.AMS = table(thetaDeg(:),chiTheta(:),repmat(K1,numel(thetaDeg),1), ...
            repmat(K2,numel(thetaDeg),1),repmat(K3,numel(thetaDeg),1), ...
            repmat(Pj,numel(thetaDeg),1),repmat(Tshape,numel(thetaDeg),1), ...
            'VariableNames',{'theta_deg','chi_theta_rel','K1','K2','K3','Pj','T'});
        fig.UserData.results.AMSSubfabrics = table(string(amsInfo.groups(:)),amsInfo.share(:),amsInfo.groupPj(:), ...
            'VariableNames',{'Subfabric','Share_of_mean_chi_pct','Pj_of_subfabric'});
        shTxt = '';
        for gg = 1:numel(amsInfo.groups)
            if amsInfo.share(gg) >= 1
                shTxt = [shTxt sprintf('%s %.0f%% (Pj %.2f); ',amsInfo.groups{gg},amsInfo.share(gg),amsInfo.groupPj(gg))]; %#ok<AGROW>
            end
        end
        setResults(resAMS,{ ...
            sprintf('K1/K2/K3: %.3f / %.3f / %.3f  (K1 along %s, K3 along %s)',K1,K2,K3,amsInfo.K1axis,amsInfo.K3axis), ...
            sprintf('Pj: %.3f | T: %.2f | L: %.3f | F: %.3f',Pj,Tshape,K1/K2,K2/K3), ...
            ['Fabric: ' amsInfo.fabricType], ...
            ['Subfabrics (share of chi): ' shTxt], ...
            sprintf('Grain alignment D = %.2f (%s); X = lineation, Z = pole to foliation.',amsInfo.D,S.fabric), ...
            'Model: domain-weighted tensor sum; MD normal, SD inverse (Ferre 2002), crystalline hematite/pyrrhotite, oblate phyllosilicates.'});
    end

    function updateHysteresis(S)
        H = Hloop_Apm(:);
        B_mT = H*mu0*1000;                             % Plot in mT
        [Mmix,Mparts,hinfo] = modelHysteresis(S,H);
        absP = absoluteMixtureProperties(S);
        % Ferrimagnetic loop = loop minus the para/dia high-field
        % slope, as after VFTB slope correction. Ms, Mrs, Hc and the Day
        % point are read from this corrected loop. The uncorrected values
        % are kept for comparison.
        Mferro = Mmix - Mparts.ParaDia;
        Hc_mT   = estimateHc(H,Mferro)*mu0*1000;
        Mr      = estimateAtH0(H,Mferro);
        MsApp   = max(abs(Mferro));
        Hc_raw_mT = estimateHc(H,Mmix)*mu0*1000;
        Mr_raw  = estimateAtH0(H,Mmix);
        Ms_raw  = max(abs(Mmix));
        % Hcr: DC demag of the SAME components that build the loop
        Hcr_mT = hinfo.Hcr_mT;
        [~,~,~,irmMetrics] = modelIRM(S,S.Birm_mT,S.Bback_mT);
        Hcr_tab5_mT = irmMetrics.Hcr_mT;
        ratioMrsMs = Mr/max(MsApp,eps);
        ratioHcrHc = Hcr_mT/max(Hc_mT,eps);
        ratioMrsMs_raw = Mr_raw/max(Ms_raw,eps);
        ratioHcrHc_raw = Hcr_mT/max(Hc_raw_mT,eps);
        slopeShare = 1 - MsApp/max(Ms_raw,eps);        % share of M at Bmax from para/dia
        % absolute: Ms at the loop maximum field (unsaturated hard phases
        % reach only part of their intrinsic Ms)
        satFrac = min(1, MsApp*hinfo.mx/max(hinfo.MsSum,eps));
        MsLoop_Am2kg = absP.Ms_Am2kg*satFrac;
        MrsLoop_Am2kg = ratioMrsMs*MsLoop_Am2kg;

        % ---- loop plot (normalized to the corrected Ms) ----
        sc = 1/max(MsApp,eps);
        cla(axLoop1);
        hRaw = plot(axLoop1,B_mT,Mmix*sc,'Color',[0.6 0.6 0.6],'LineWidth',1.2); hold(axLoop1,'on');
        hCor = plot(axLoop1,B_mT,Mferro*sc,'k','LineWidth',2);
        hP = gobjects(0); lp = {};
        partNames = {'SP','SD','PSD','MD','Hard','ParaDia'}; partLab = {'SP','SD','PSD','MD','Hard','Para+Dia'};
        for kk = 1:numel(partNames)
            v = Mparts.(partNames{kk})*sc;
            if max(abs(v)) > 0.01
                hP(end+1) = plot(axLoop1,B_mT,v,'--','LineWidth',1); %#ok<AGROW>
                lp{end+1} = partLab{kk}; %#ok<AGROW>
            end
        end
        % view: +-6 Hcr (at least 300 mT) so soft loops are readable;
        % hard (hematite/goethite) mixtures keep the full field range
        Bx = max(abs(B_mT));
        Bv = Bx;
        if isfinite(Hcr_mT), Bv = min(Bx, max(300, 6*Hcr_mT)); end
        yline(axLoop1,1,':','Color',[0.1 0.3 0.6]); yline(axLoop1,-1,':','Color',[0.1 0.3 0.6]);
        text(axLoop1,-0.97*Bv,1.1,sprintf('Ms (slope-corrected) = %.3g Am^2/kg%s',MsLoop_Am2kg,absP.perShort),'Color',[0.1 0.3 0.6],'FontSize',10);
        if isfinite(Mr)
            plot(axLoop1,[0 0],[Mr -Mr]*sc,'o','MarkerSize',7,'MarkerFaceColor',[0.85 0.33 0.1],'MarkerEdgeColor','w');
            text(axLoop1,-0.03*Bv,max(Mr*sc+0.04,0.32),sprintf('Mrs = %.3g Am^2/kg (Mrs/Ms %.2f)',MrsLoop_Am2kg,ratioMrsMs), ...
                'Color',[0.85 0.33 0.1],'FontSize',10,'HorizontalAlignment','right','VerticalAlignment','bottom');
        end
        if isfinite(Hc_mT)
            plot(axLoop1,[-Hc_mT Hc_mT],[0 0],'s','MarkerSize',7,'MarkerFaceColor',[0 0.45 0.74],'MarkerEdgeColor','w');
            text(axLoop1,-Hc_mT-0.02*Bv,0.05,sprintf('Hc = %.1f mT',Hc_mT),'Color',[0 0.45 0.74], ...
                'FontSize',10,'HorizontalAlignment','right','VerticalAlignment','bottom');
        end
        xline(axLoop1,0,'-','Color',[0.8 0.8 0.8]); yline(axLoop1,0,'-','Color',[0.8 0.8 0.8]);
        hold(axLoop1,'off'); grid(axLoop1,'on');
        xlim(axLoop1,[-Bv Bv]); ylim(axLoop1,[-1.3 1.3]);   % raw loop may run off-scale when para/dia dominate
        legend(axLoop1,[hRaw hCor hP],[{'As measured (with para/dia slope)','Slope-corrected'} lp], ...
            'Location','southeast','FontSize',9,'NumColumns',2);
        xlabel(axLoop1,'Field B = \mu_0H (mT)'); ylabel(axLoop1,'M / Ms (slope-corrected)');
        title(axLoop1,sprintf('Hc %.1f mT | Hcr %.1f mT | Mrs/Ms %.2f | Hcr/Hc %.2f',Hc_mT,Hcr_mT,ratioMrsMs,ratioHcrHc));

        % ---- Day plot with published limits ----
        scheme = dayLimitsDD.Value;
        cla(axDay); hold(axDay,'on');
        xl = [1 12]; yl = [0.005 1.2];
        hL = gobjects(0); lL = {};
        if any(strcmp(scheme,{'Day et al. (1977)','Both'}))
            c1 = [0.25 0.25 0.25];
            hL(end+1) = plot(axDay,[1.5 1.5],yl,'--','Color',c1,'LineWidth',1.1); %#ok<AGROW>
            plot(axDay,[4 4],yl,'--','Color',c1,'LineWidth',1.1);
            plot(axDay,xl,[0.5 0.5],'--','Color',c1,'LineWidth',1.1);
            plot(axDay,xl,[0.1 0.1],'--','Color',c1,'LineWidth',1.1);
            lL{end+1} = 'Day et al. (1977) limits'; %#ok<AGROW>
        end
        if any(strcmp(scheme,{'Dunlop (2002)','Both'}))
            c2 = [0.55 0.35 0.65];
            hL(end+1) = plot(axDay,[2 2],yl,':','Color',c2,'LineWidth',1.5); %#ok<AGROW>
            plot(axDay,[5 5],yl,':','Color',c2,'LineWidth',1.5);
            plot(axDay,xl,[0.5 0.5],':','Color',c2,'LineWidth',1.5);
            plot(axDay,xl,[0.02 0.02],':','Color',c2,'LineWidth',1.5);
            lL{end+1} = 'Dunlop (2002) limits'; %#ok<AGROW>
        end
        text(axDay,1.04,0.85,'SD','FontWeight','bold','Color',[0.3 0.3 0.3]);
        text(axDay,2.25,0.26,'PSD','FontWeight','bold','Color',[0.3 0.3 0.3]);
        text(axDay,6.5,0.011,'MD','FontWeight','bold','Color',[0.3 0.3 0.3]);
        if isfinite(ratioHcrHc) && isfinite(ratioMrsMs)
            hL(end+1) = plot(axDay,ratioHcrHc,ratioMrsMs,'o','MarkerSize',10,'MarkerFaceColor',[0.85 0.1 0.1],'MarkerEdgeColor','w'); %#ok<AGROW>
            lL{end+1} = 'Model (slope-corrected)'; %#ok<AGROW>
        end
        if slopeShare > 0.05 && isfinite(ratioHcrHc_raw) && isfinite(ratioMrsMs_raw) && ratioMrsMs_raw > 0
            hL(end+1) = plot(axDay,ratioHcrHc_raw,ratioMrsMs_raw,'o','MarkerSize',9,'MarkerEdgeColor',[0.85 0.1 0.1],'LineWidth',1.2); %#ok<AGROW>
            lL{end+1} = 'Model, no slope correction'; %#ok<AGROW>
            plot(axDay,[ratioHcrHc_raw ratioHcrHc],[ratioMrsMs_raw ratioMrsMs],':','Color',[0.85 0.1 0.1]);
        end
        mh = fig.UserData.measuredHyst;
        mRatioM = mh.Mrs_Am2kg/mh.Ms_Am2kg; mRatioH = mh.Hcr_mT/mh.Hc_mT;
        if all(isfinite([mRatioM mRatioH])) && mRatioM > 0 && mRatioH > 0
            hL(end+1) = plot(axDay,mRatioH,mRatioM,'d','MarkerSize',10,'MarkerFaceColor',[0 0.45 0.74],'MarkerEdgeColor','w'); %#ok<AGROW>
            lL{end+1} = 'Measured'; %#ok<AGROW>
        end
        set(axDay,'XScale','log','YScale','log');
        xlim(axDay,xl); ylim(axDay,yl);
        xticks(axDay,[1 1.5 2 3 4 5 7 10]); yticks(axDay,[0.01 0.02 0.05 0.1 0.2 0.5 1]);
        xlabel(axDay,'Hcr/Hc'); ylabel(axDay,'Mrs/Ms');
        if ~isempty(hL), legend(axDay,hL,lL,'Location','southwest','FontSize',9); end
        grid(axDay,'on'); hold(axDay,'off');

        % ---- model vs measured table ----
        modelVals = [MsLoop_Am2kg; MrsLoop_Am2kg; Hc_mT; Hcr_mT; ratioMrsMs; ratioHcrHc];
        measVals  = [mh.Ms_Am2kg; mh.Mrs_Am2kg; mh.Hc_mT; mh.Hcr_mT; mRatioM; mRatioH];
        hystReportTable.Data = hystReportRows(modelVals,measVals);

        fig.UserData.results.Hysteresis = table(H,B_mT,Mmix,Mferro,Mparts.SP,Mparts.SD,Mparts.PSD,Mparts.MD,Mparts.Hard,Mparts.ParaDia, ...
            'VariableNames',{'H_Aperm','B_mT','M_mix_rel','M_slope_corrected_rel','M_SP','M_SD','M_PSD','M_MD','M_Hard','M_ParaDia'});
        dayClass = dayPlotClass(ratioMrsMs,ratioHcrHc,scheme);
        fig.UserData.results.DayMetrics = table(Hc_mT,Hcr_mT,Hcr_tab5_mT,hinfo.Bmax_mT,ratioMrsMs,ratioHcrHc, ...
            Hc_raw_mT,ratioMrsMs_raw,ratioHcrHc_raw,slopeShare,string(scheme),string(dayClass), ...
            'VariableNames',{'Hc_mT','Hcr_mT','Hcr_Tab5_IRM_pulse_mT','Loop_Bmax_mT','Mrs_over_Ms','Hcr_over_Hc', ...
            'Hc_uncorrected_mT','Mrs_over_Ms_uncorrected','Hcr_over_Hc_uncorrected','ParaDia_share_at_Bmax','Day_limits','Day_region_proxy'});
        fig.UserData.results.HysteresisReport = table( ...
            ["Ms";"Mrs";"Hc";"Hcr";"Mrs/Ms";"Hcr/Hc"],["Am2/kg";"Am2/kg";"mT";"mT";"-";"-"], ...
            modelVals,measVals,repmat(string(mh.source),6,1), ...
            'VariableNames',{'Parameter','Unit','Model','Measured','Measured_source'});
        fig.UserData.results.HysteresisBackfield = table(hinfo.backB_mT,hinfo.back_norm, ...
            'VariableNames',{'Backfield_mT','M_over_Mrs'});
        setResults(resLoop,{ ...
            sprintf('Hc: %.1f mT | Hcr: %.1f mT (DC demag after %.0f mT)',Hc_mT,Hcr_mT,hinfo.Bmax_mT), ...
            sprintf('Hcr Tab 5 (backfield after IRM pulse): %.1f mT',Hcr_tab5_mT), ...
            sprintf('Ms %.3g | Mrs %.3g Am2/kg (at %.0f mT, slope-corrected), %s',MsLoop_Am2kg,MrsLoop_Am2kg,hinfo.Bmax_mT,absP.perWhat), ...
            sprintf('Mrs/Ms: %.3f | Hcr/Hc: %.2f',ratioMrsMs,ratioHcrHc), ...
            sprintf('Para+dia share of M at %.0f mT: %.0f %% (chi %.3g m3/kg)',hinfo.Bmax_mT,100*slopeShare,absP.chiParaDia_m3kg), ...
            sprintf('Without slope correction: Mrs/Ms %.3f | Hcr/Hc %.2f',ratioMrsMs_raw,ratioHcrHc_raw), ...
            ['Day region (' scheme '): ' dayClass], ...
            'Caveat: SD+MD mixtures, SP grains, interactions and non-magnetite minerals all move Day points (Roberts et al. 2018).', ...
            'Model: one CLG switching-field distribution per component for loop, Hcr, IRM and AF'});
    end

    function D6 = hystReportRows(modelVals,measVals)
        % Rows of the Tab 4 model vs measured table
        names = {'Ms (Am2/kg)';'Mrs (Am2/kg)';'Hc (mT)';'Hcr (mT)';'Mrs/Ms';'Hcr/Hc'};
        D6 = [names, cell(6,1), cell(6,1)];
        for rr = 1:6   % 4 significant figures; blank when undefined
            if isfinite(modelVals(rr)), D6{rr,2} = round(modelVals(rr),4,'significant'); end
            if isfinite(measVals(rr)),  D6{rr,3} = round(measVals(rr),4,'significant'); end
        end
    end

    function measuredHystEdited(event)
        % Store typed measured values (rows 1-4); ratio rows are
        % computed and cannot be edited.
        r = event.Indices(1);
        keys = {'Ms_Am2kg','Mrs_Am2kg','Hc_mT','Hcr_mT'};
        if r > 4
            uialert(fig,'Mrs/Ms and Hcr/Hc are computed from the four values above.','Computed row');
            updateActive(); return;
        end
        v = event.NewData;
        if ischar(v) || isstring(v), v = str2double(v); end
        if isempty(v) || ~isfinite(v) || v <= 0, v = NaN; end
        fig.UserData.measuredHyst.(keys{r}) = v;
        fig.UserData.measuredHyst.source = 'manual entry';
        updateActive();
    end

    % ================= Magnetic-fraction basis =================
    function [dOut,concOutPct] = convertTableBasis(dIn,fromBasis,toBasis,concInPct)
        % Convert column 1 of the mixture table between abundance bases via
        % mass % of the whole sample. concInPct = magnetic-mineral mass % used
        % when fromBasis is Magnetic fraction % (NaN = unknown -> 100, i.e. no
        % matrix). concOutPct = magnetic mass % of the converted table.
        dOut = double(dIn);
        rhoCol = reshape([P.density_gcm3],[],1);
        colIn = dOut(:,1); colIn(~isfinite(colIn) | colIn < 0) = 0;
        if strcmp(fromBasis,'Magnetic fraction %')
            cIn = concInPct; if ~isfinite(cIn), cIn = 100; end
            massAll = magneticToMassPct(colIn,cIn);
        else
            [~,massAll] = convertAbundanceBasis(colIn,rhoCol,fromBasis);
        end
        if strcmp(toBasis,'Magnetic fraction %')
            [dOut(:,1),concOutPct] = massToMagneticPct(massAll);
        else
            [~,~,volAll] = convertAbundanceBasis(massAll,rhoCol,'Mass %');
            if strcmp(toBasis,'Mass %'), dOut(:,1) = massAll; else, dOut(:,1) = volAll; end
            concOutPct = sum(massAll(1:7));
        end
        dOut = formatMixtureTable(dOut);
    end

    function massAll = magneticToMassPct(colIn,concPctIn)
        % rows 1-7: relative mass % of magnetic minerals; rows 8-9: matrix
        % mass split; concPctIn: magnetic minerals as mass % of the sample.
        colIn = double(colIn(:)); colIn(~isfinite(colIn) | colIn < 0) = 0;
        fMag = colIn(1:7); if sum(fMag) <= 0, fMag = mixData0(1:7,1); end
        fMat = colIn(8:9); if sum(fMat) <= 0, fMat = mixData0(8:9,1); end
        cFrac = min(max(double(concPctIn),0),100)/100;
        massAll = 100*[cFrac*fMag./sum(fMag); (1 - cFrac)*fMat./sum(fMat)];
    end

    function [colOut,concOutPct] = massToMagneticPct(massAll)
        massAll = double(massAll(:)); massAll(~isfinite(massAll) | massAll < 0) = 0;
        if sum(massAll) <= 0, massAll = mixData0(:,1); end
        massAll = 100*massAll./sum(massAll);
        concOutPct = sum(massAll(1:7));
        if concOutPct > 0, aMag = 100*massAll(1:7)./concOutPct; else, aMag = 100*mixData0(1:7,1)./sum(mixData0(1:7,1)); end
        if sum(massAll(8:9)) > 0, aMat = 100*massAll(8:9)./sum(massAll(8:9)); else, aMat = 100*mixData0(8:9,1)./sum(mixData0(8:9,1)); end
        colOut = [aMag; aMat];
    end

    function setConcFromConversion(concOutPct)
        % After converting INTO the Magnetic fraction % basis: keep the
        % concentration that the previous table implied (known), unless the
        % table had no matrix (then Unknown).
        if ~strcmp(basisDD.Value,'Magnetic fraction %') || ~isfinite(concOutPct), return; end
        if concOutPct >= 99.999
            ckConcUnknown.Value = true;
        else
            edConc.Value = max(1e-6,min(100,concOutPct));
            ckConcUnknown.Value = false;
        end
    end

    function onBasisChanged(event)
        prevBasis = event.PreviousValue; newBasis = event.Value;
        concPrev = NaN;
        if strcmp(prevBasis,'Magnetic fraction %') && ~ckConcUnknown.Value
            concPrev = edConc.Value;
        end
        [tblNew,concOut] = convertTableBasis(double(mixTable.Data),prevBasis,newBasis,concPrev);
        appNew = convertTableBasis(double(fig.UserData.appliedMixData),prevBasis,newBasis,concPrev);
        mixTable.Data = tblNew;
        fig.UserData.appliedMixData = appNew;
        fig.UserData.mixHistory = {};   % undo states belong to the old basis
        clearMixtureLocks();
        setConcFromConversion(concOut);
        refreshBasisControls();
        styleMixtureCompatibilityCells();
        maybeUpdateAll();
        if strcmp(newBasis,'Magnetic fraction %')
            if ckConcUnknown.Value
                cTxt = 'concentration Unknown';
            else
                cTxt = sprintf('concentration %.3g mass %% taken from the previous table (tick Unknown if it is not known)',edConc.Value);
            end
            status.Text = ['Table converted to Magnetic fraction %: rows 1-7 = relative mass % of magnetic minerals, rows 8-9 = matrix split; ' cTxt '. Undo history cleared.'];
        else
            status.Text = sprintf('Table converted from %s to %s through mass %%. Undo history cleared.',prevBasis,newBasis);
        end
        status.FontColor = [0.10 0.35 0.70];
    end

    function refreshBasisControls()
        isMag = strcmp(basisDD.Value,'Magnetic fraction %');
        onOff = 'off'; if isMag, onOff = 'on'; end
        edConc.Enable = onOff; ckConcUnknown.Enable = onOff;
        edChiMeas.Enable = onOff;
        cn = colNames; if isMag, cn{1} = 'Rel. mass %'; end
        mixTable.ColumnName = cn;
    end

    function onConcChanged()
        ckConcUnknown.Value = false;   % typing a value means it is known
        maybeUpdateAll();
    end

    function txtOut = magConcText(S)
        if S.isMagneticBasis && ~S.magConcKnown
            txtOut = 'Magnetic minerals: concentration unknown (model = magnetic fraction only)';
        elseif S.isMagneticBasis
            txtOut = sprintf('Magnetic minerals: %.3g mass %% of the sample',S.magConcPct);
        else
            txtOut = sprintf('Magnetic minerals: %.3g mass %% of the sample (%s table)',S.magConcPct,S.abundanceBasis);
        end
    end

    function estimateConcFromChi()
        % chi_bulk = c*chi_mag + (1-c)*chi_matrix is exact for mass
        % susceptibilities (they add by mass fraction), so one measured
        % chi gives c for the current magnetic mix and matrix split.
        if ~strcmp(basisDD.Value,'Magnetic fraction %')
            status.Text = 'Concentration estimate needs the Magnetic fraction % basis.';
            status.FontColor = [0.75 0.10 0.10]; return;
        end
        chiMeas = str2double(strrep(strtrim(edChiMeas.Value),',','.'));
        if ~isfinite(chiMeas)
            status.Text = 'Type the measured mass susceptibility in m3/kg (e.g. 4.6e-7), or press Use MS2B chi.';
            status.FontColor = [0.75 0.10 0.10]; return;
        end
        Smag = getMixtureState(100); Smat = getMixtureState(0);
        Amag = absoluteMixtureProperties(Smag); Amat = absoluteMixtureProperties(Smat);
        chiMag = Amag.chiLF_m3kg; chiMat = Amat.chiLF_m3kg;
        if ~(chiMag > chiMat)
            status.Text = 'Cannot estimate: the magnetic fraction is not more susceptible than the matrix for this table.';
            status.FontColor = [0.75 0.10 0.10]; return;
        end
        cFrac = (chiMeas - chiMat)/(chiMag - chiMat);
        noteTxt = '';
        if cFrac <= 0
            cFrac = 1e-8;
            noteTxt = ' Measured chi is at or below the matrix chi: the matrix is probably less paramagnetic than assumed (rows 8-9), or the value is volume chi.';
        elseif cFrac > 1
            cFrac = 1;
            noteTxt = ' Measured chi exceeds that of the pure magnetic fraction: check units (m3/kg) or the magnetic mix.';
        end
        edConc.Value = max(1e-6,100*cFrac);
        ckConcUnknown.Value = false;
        fig.UserData.results.ConcentrationFromChi = table(chiMeas,chiMag,chiMat,100*cFrac, ...
            string(sprintf('MS2 LF %g Hz; magnetic mix and matrix split from the applied table',fig.UserData.instrumentRegistry.MS2.MS2B_LF_Hz)), ...
            'VariableNames',{'chi_measured_m3kg','chi_magnetic_fraction_m3kg','chi_matrix_m3kg','MagneticConc_massPct','Note'});
        maybeUpdateAll();
        status.Text = sprintf(['Estimated magnetic-mineral concentration: %.3g mass %% (chi measured %.3g; magnetic fraction %.3g; ' ...
            'matrix %.3g m3/kg).%s'],100*cFrac,chiMeas,chiMag,chiMat,noteTxt);
        status.FontColor = [0.10 0.45 0.10];
    end

    function fillChiFromMS2B()
        A = fig.UserData.activeMeasuredChiF;
        if ~A.active || isempty(A.summary) || height(A.summary) < 1
            status.Text = 'No active MS2B dataset: select one in Data > Datasets and press Overlay selected.';
            status.FontColor = [0.75 0.10 0.10]; return;
        end
        lfMean = tableNumericScalar(A.summary,'LF_mean');
        unitTxt = lower(char(string(tableTextScalar(A.summary,'InputUnit'))));
        basisTxt = char(string(tableTextScalar(A.summary,'MeasurementBasis')));
        mult = unitMultiplierFromText(unitTxt);
        chiVal = NaN; msg = '';
        switch basisTxt
            case 'Mass-specific susceptibility'
                if contains(unitTxt,'kg')
                    chiVal = lfMean*mult;
                else
                    msg = 'Mass-specific MS2B data need a unit in m3/kg (e.g. 10^-8 m3/kg).';
                end
            case 'Bulk or volume susceptibility'
                wG = tableNumericScalar(A.summary,'Weight_g'); vCc = tableNumericScalar(A.summary,'Volume_cc');
                if isfinite(wG) && isfinite(vCc) && wG > 0 && vCc > 0
                    rhoS = 1000*wG/vCc;   % kg/m3
                    chiVal = lfMean*mult/rhoS;
                else
                    msg = 'Volume susceptibility needs Weight_g and Volume_cc in the imported sample metadata.';
                end
            otherwise
                msg = 'Set Measurement basis and Input unit in Data > MS2B options (mass-specific or volume SI).';
        end
        if ~isfinite(chiVal)
            status.Text = ['Cannot convert the active MS2B value. ' msg];
            status.FontColor = [0.75 0.10 0.10]; return;
        end
        edChiMeas.Value = sprintf('%.4g',chiVal);
        status.Text = sprintf('chi from MS2B sample %s: %.4g m3/kg (%s, unit "%s"). Press Estimate conc.', ...
            char(string(A.sampleCode)),chiVal,basisTxt,unitTxt);
        status.FontColor = [0.10 0.35 0.70];
    end

    function mult = unitMultiplierFromText(unitTxt)
        % '10^-5 SI', '10-8 m3/kg', '1e-8 m3/kg', 'x 10^-5' -> power of ten
        mult = 1;
        tok = regexp(unitTxt,'(?:10\s*\^?\s*|\de|^e)\s*(-\s*\d+)','tokens','once');
        if ~isempty(tok)
            mult = 10^str2double(strrep(tok{1},' ',''));
        end
    end

    function T = magneticContributionTable(S)
        % Share of each magnetic mineral in the magnetic MASS and in the
        % signals it produces (chi at MS2 LF, Ms, SIRM at the highest IRM
        % step). Signals add linearly, so each mineral is evaluated alone
        % with the mixture density. Matrix row: share of the bulk sample.
        nMin = numel(P);
        chiI = zeros(nMin,1); msI = chiI; sirmI = chiI;
        for ii = 1:nMin
            if S.minFrac(ii) <= 0, continue; end
            Si = S; Si.minFrac = zeros(size(S.minFrac)); Si.minFrac(ii) = S.minFrac(ii);
            Ai = absoluteMixtureProperties(Si);
            chiI(ii) = Ai.chiLF_m3kg; msI(ii) = Ai.Ms_Am2kg; sirmI(ii) = Ai.SIRM_Am2kg;
        end
        mg = 1:7;
        shareOf = @(v) 100*v(mg)./max(sum(v(mg)),eps);
        massSh = shareOf(S.massPct(:)); chiSh = shareOf(chiI); msSh = shareOf(msI); sirmSh = shareOf(sirmI);
        matMass = sum(S.massPct(8:9)); matChi = NaN;
        if abs(sum(chiI)) > 0, matChi = 100*sum(chiI(8:9))/sum(chiI); end
        if (S.isMagneticBasis && ~S.magConcKnown) || matMass <= 0
            matMass = NaN; matChi = NaN;
        end
        names = [mineralNames(mg); {'Matrix (% of bulk)'}];
        T = table(string(names),[massSh; matMass],[chiSh; matChi],[msSh; NaN],[sirmSh; NaN], ...
            [chiI(mg); sum(chiI(8:9))],[msI(mg); 0],[sirmI(mg); 0], ...
            'VariableNames',{'Mineral','Mass_pct_of_magnetic','ChiLF_share_pct','Ms_share_pct','SIRM_share_pct', ...
            'ChiLF_m3kg','Ms_Am2kg','SIRM_Am2kg'});
        T.Note = repmat(string(magConcText(S)),height(T),1);
    end

    function updateContributions(S)
        T = magneticContributionTable(S);
        fig.UserData.results.MagneticContributions = T;
        cellOut = cell(height(T),5);
        for rr = 1:height(T)
            cellOut{rr,1} = char(T.Mineral(rr));
            vals = [T.Mass_pct_of_magnetic(rr) T.ChiLF_share_pct(rr) T.Ms_share_pct(rr) T.SIRM_share_pct(rr)];
            for cc = 1:4
                if isfinite(vals(cc)), cellOut{rr,cc+1} = round(vals(cc),1); end
            end
        end
        contribTable.Data = cellOut;
    end
    % =====================================================================

    function updateIRM(S)
        [IRM,gap,back,metrics] = modelIRM(S,S.Birm_mT,S.Bback_mT);
        absP = absoluteMixtureProperties(S);
        [BgapSmooth,IRM_SG,gapSmooth,gapPeakB,gapPeakY,~,gapIntervals,gap_peak_scale] = smoothDerivativeSpectrum(S.Birm_mT,IRM,'log10','positive',S.smoothHalfWidth,S.smoothSigmaPts);
        gapHalf = gapHalfSlopeMarkers(BgapSmooth,gapSmooth,gapPeakB,S.Birm_mT,IRM);
        cla(axIRM1);
        hIrm = semilogx(axIRM1,S.Birm_mT,IRM,'ko-','LineWidth',1.8,'MarkerSize',4); hold(axIRM1,'on');
        hIrmSG = semilogx(axIRM1,BgapSmooth,IRM_SG,'Color',[0 0.31 0.62],'LineWidth',2);
        hGap = semilogx(axIRM1,BgapSmooth,gapSmooth,'r--','LineWidth',1.5);
        hHalf = gobjects(1);
        if isstruct(gapHalf) && isfinite(gapHalf.PeakX)
            xline(axIRM1,gapHalf.PeakX,'r--','GAP peak','LabelOrientation','aligned');
            if isfinite(gapHalf.LeftX),  xline(axIRM1,gapHalf.LeftX,':','50% up','LabelOrientation','aligned'); end
            if isfinite(gapHalf.RightX), xline(axIRM1,gapHalf.RightX,':','50% down','LabelOrientation','aligned'); end
            markerX = [gapHalf.LeftX gapHalf.PeakX gapHalf.RightX];
            markerY = [gapHalf.LeftIRM gapHalf.PeakIRM gapHalf.RightIRM];
            ok = isfinite(markerX) & isfinite(markerY);
            if any(ok)
                hHalf = semilogx(axIRM1,markerX(ok),markerY(ok),'bs','MarkerFaceColor','y', ...
                    'MarkerSize',6,'LineStyle','none');
            end
        end
        addSpectrumPeakLabels(axIRM1,gapPeakB,gapPeakY,'mT');
        hold(axIRM1,'off'); grid(axIRM1,'on'); ylim(axIRM1,[0 1.08]);
        if isgraphics(hHalf)
            legend(axIRM1,[hIrm hIrmSG hGap hHalf],{'IRM steps','IRM Spline+Gaussian','GAP first derivative','GAP peak/50% on IRM'},'Location','southeast');
        else
            legend(axIRM1,[hIrm hIrmSG hGap],{'IRM steps','IRM Spline+Gaussian','GAP first derivative'},'Location','southeast');
        end
        xlabel(axIRM1,'Pulse field B (mT)');
        ylabel(axIRM1,'SIRM-normalized value');
        title(axIRM1,sprintf('B1/2 %.1f mT | S-ratio %.2f | IM-10-30 limit <=%.0f mT',metrics.BhalfMix_mT,metrics.Sratio,fig.UserData.instrumentRegistry.IM1030.pulse_mT_max));

        cla(axIRM2);
        plot(axIRM2,S.Bback_mT,back,'ko-','LineWidth',1.8,'MarkerSize',4); hold(axIRM2,'on');
        yline(axIRM2,0,':'); xline(axIRM2,-300,':','-300 mT');
        hold(axIRM2,'off'); grid(axIRM2,'on'); ylim(axIRM2,[-1.05 1.05]);
        xlabel(axIRM2,'Backfield B (mT)');
        ylabel(axIRM2,'IRM/SIRM');
        title(axIRM2,sprintf('Backfield: Hcr = %.1f mT | applied limit <=%.0f mT',metrics.Hcr_mT,fig.UserData.instrumentRegistry.IM1030.pulse_mT_max));

        fig.UserData.results.IRM = table(S.Birm_mT,IRM,gap,'VariableNames',{'B_mT','IRM_norm','GAP_raw_norm'});
        fig.UserData.results.IRM_GAP_Smooth = table(BgapSmooth,IRM_SG,gapSmooth,'VariableNames',{'B_mT','IRM_spline_gaussian_norm','GAP_spline_norm'});
        fig.UserData.results.IRM_GAP_Peaks = intervalTable(gapIntervals,'B_mT');
        fig.UserData.results.IRM_GAP_HalfSlope = gapHalfSlopeTable(gapHalf);
        fig.UserData.results.Backfield = table(S.Bback_mT,back,'VariableNames',{'Backfield_mT','IRM_over_SIRM'});
        setResults(resIRM,{ ...
            sprintf('Bulk B1/2: %.1f mT',metrics.BhalfMix_mT), ...
            sprintf('Hcr: %.1f mT',metrics.Hcr_mT), ...
            sprintf('S-ratio(300): %.3f',metrics.Sratio), ...
            sprintf('HIRM_300 / SIRM: %.3f (high-coercivity share)',metrics.HIRM), ...
            sprintf('Absolute: SIRM(%.0f mT) %.3g Am2/kg | HIRM %.3g Am2/kg, %s',absP.Bsirm_mT,absP.SIRM_Am2kg,metrics.HIRM*absP.SIRM_Am2kg,absP.perWhat), ...
            ['Spline+Gaussian GAP peak: ' firstPeakText(gapPeakB,'mT')], ...
            ['GAP 50% slope bounds: ' gapHalfSlopeText(gapHalf)], ...
            sprintf('Peak_scale_rel (GAP): %.4g (pre-normalization max of the smoothed derivative; compare across mixtures)',gap_peak_scale), ...
            'Markers: peak and 50% slope bounds are plotted on the IRM curve.', ...
            'Status: normalized CLG forward model; amplitudes literature-calibrated'});
    end

    function updateARM(S)
        [ARM,pCenters,pARM,metrics] = modelARM(S,S.AFarm_mT);
        cla(axARM1);
        plot(axARM1,S.AFarm_mT,ARM,'ko-','LineWidth',1.8,'MarkerSize',4); hold(axARM1,'on');
        stairs(axARM1,pCenters,pARM,'r','LineWidth',1.3);
        xline(axARM1,S.armPeak_mT,':','AF peak');
        hold(axARM1,'off'); grid(axARM1,'on'); ylim(axARM1,[0 1.05]);
        legend(axARM1,{'ARM acquisition','pARM window'},'Location','southeast');
        xlabel(axARM1,'Peak AF (mT)');
        ylabel(axARM1,'Normalized ARM');
        title(axARM1,sprintf('ARM bias %.0f uT | PAM1 DC <=%.0f uT | AF <=%.0f mT',S.bias_uT,fig.UserData.instrumentRegistry.LDA5PAM1.ARM_DC_uT_max,fig.UserData.instrumentRegistry.LDA5PAM1.AF_mT_peak_max));

        cla(axARM2);
        carrierPct = metrics.carrierPct(:)';
        bar(axARM2,carrierPct);
        axARM2.XTick = 1:5;
        axARM2.XTickLabel = {'SP/visc.','SD','PSD','MD','Hard'};
        ylabel(axARM2,'Modeled ARM carrier contribution (%)');
        grid(axARM2,'on');
        title(axARM2,'ARM carrier contribution proxy | stable remanence weighted');
        ylim(axARM2,[0 max(100,1.15*max(carrierPct))]);
        for kk = 1:numel(carrierPct)
            text(axARM2,kk,carrierPct(kk)+2,sprintf('%.0f%%',carrierPct(kk)), ...
                'HorizontalAlignment','center','FontSize',9);
        end

        fig.UserData.results.ARM = table(S.AFarm_mT,ARM,'VariableNames',{'PeakAF_mT','ARM_norm'});
        fig.UserData.results.pARM = table(pCenters,pARM,'VariableNames',{'AF_window_center_mT','pARM_norm'});
        fig.UserData.results.ARMCarrierContribution = table(string({'SP_or_viscous';'SD';'PSD';'MD';'Hard'}),carrierPct(:), ...
            'VariableNames',{'Carrier_class','ARM_contribution_percent'});
        [~,imax] = max(pARM);
        if isempty(imax) || isempty(pCenters), peakTxt = 'n/a'; else, peakTxt = sprintf('%.1f mT',pCenters(imax)); end
        setResults(resARM,{ ...
            sprintf('Bias field: %.0f uT',S.bias_uT), ...
            sprintf('ARM at peak AF: %.3f norm.',ARM(end)), ...
            sprintf('pARM proxy peak: %s',peakTxt), ...
            sprintf('Carrier contribution: SP %.0f%% | SD %.0f%% | PSD %.0f%% | MD %.0f%% | Hard %.0f%%',metrics.carrierPct(1),metrics.carrierPct(2),metrics.carrierPct(3),metrics.carrierPct(4),metrics.carrierPct(5)), ...
            sprintf('ARM (AF %.0f mT): %.3g Am2/kg | chiARM %.3g m3/kg, %s',S.armPeak_mT,metrics.ARM_Am2kg,metrics.chiARM_m3kg,metrics.perWhat), ...
            sprintf('chiARM/SIRM: %.2f x10^-3 m/A | ARM/SIRM: %.4f | chiARM/chi: %.1f',1000*metrics.chiARM_over_SIRM_mA,metrics.ARM_over_SIRM,metrics.chiARM_over_chi), ...
            'Guide (chiARM/SIRM): > 1 x10^-3 m/A dispersed SD grains; < 0.2 x10^-3 m/A coarse primary grains. Interactions lower it.', ...
            'Status: pARM is incremental proxy, not true window pARM; efficiencies are representative literature values'});
        fig.UserData.results.ARMSummary = table(S.bias_uT,S.armPeak_mT,metrics.ARM_Am2kg,metrics.chiARM_m3kg, ...
            metrics.chiARM_over_SIRM_mA,metrics.ARM_over_SIRM,metrics.chiARM_over_chi,string(metrics.perWhat), ...
            'VariableNames',{'Bias_uT','AF_peak_mT','ARM_Am2kg','chiARM_m3kg','chiARM_over_SIRM_m_per_A','ARM_over_SIRM','chiARM_over_chi','Basis'});
    end

    function updateAF(S)
        [Mrem,spectrum,MDF] = modelAF(S,S.AFdemag_mT);
        [AFspline,MremSpline,spectrumSpline,peakAF,peakSpectrum,afInterval,afIntervals,af_peak_scale] = smoothDerivativeSpectrum(S.AFdemag_mT,Mrem,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts);
        AF75 = xAtCurveLevel(AFspline,MremSpline,0.75);
        AF25 = xAtCurveLevel(AFspline,MremSpline,0.25);
        cla(axAF1);
        hStep = plot(axAF1,S.AFdemag_mT,Mrem,'ko-','LineWidth',1.6,'MarkerSize',4); hold(axAF1,'on');
        hSpline = plot(axAF1,AFspline,MremSpline,'Color',[0 0.31 0.62],'LineWidth',2);
        yline(axAF1,0.75,':','0.75 M/M0');
        yline(axAF1,0.25,':','0.25 M/M0');
        if isfinite(AF75)
            xline(axAF1,AF75,'g--','M/M0=0.75','LabelOrientation','aligned');
            plot(axAF1,AF75,0.75,'gd','MarkerFaceColor','g','MarkerSize',6);
        end
        if isfinite(AF25)
            xline(axAF1,AF25,'--','M/M0=0.25','Color',[0.6 0.2 0.8],'LabelOrientation','aligned');
            plot(axAF1,AF25,0.25,'d','Color',[0.6 0.2 0.8],'MarkerFaceColor',[0.85 0.65 1],'MarkerSize',6);
        end
        yline(axAF1,0.5,':'); if isfinite(MDF), xline(axAF1,MDF,'r--','MDF'); end
        hold(axAF1,'off'); grid(axAF1,'on'); ylim(axAF1,[0 1.05]);
        legend(axAF1,[hStep hSpline],{'experimental steps','Spline+Gaussian smooth'},'Location','northeast');
        xlabel(axAF1,'Peak AF (mT)'); ylabel(axAF1,'M/M0');
        title(axAF1,sprintf('AF demagnetization, MDF = %.1f mT | LDA5 AF limit <=%.0f mT',MDF,fig.UserData.instrumentRegistry.LDA5PAM1.AF_mT_peak_max));

        cla(axAF2);
        hDiscrete = plot(axAF2,S.AFdemag_mT,spectrum,'o-','Color',[0.45 0.45 0.45], ...
            'LineWidth',1.1,'MarkerSize',4); hold(axAF2,'on');
        hCont = plot(axAF2,AFspline,spectrumSpline,'Color',[0 0.31 0.62],'LineWidth',2);
        addSpectrumPeakLabels(axAF2,peakAF,peakSpectrum,'mT');
        hold(axAF2,'off');
        xlabel(axAF2,'Peak AF (mT)'); ylabel(axAF2,'Removal spectrum');
        grid(axAF2,'on');
        ylim(axAF2,[0 1.08]);
        legend(axAF2,[hDiscrete hCont],{'step derivative','Spline+Gaussian derivative'},'Location','southwest');
        title(axAF2,sprintf('Removal spectrum | LDA5 AF limit <=%.0f mT',fig.UserData.instrumentRegistry.LDA5PAM1.AF_mT_peak_max));

        fig.UserData.results.AFDemag = table(S.AFdemag_mT,Mrem,spectrum,'VariableNames',{'PeakAF_mT','M_over_M0','Removal_spectrum'});
        fig.UserData.results.AFDemagSpline = table(AFspline,MremSpline,spectrumSpline, ...
            'VariableNames',{'PeakAF_mT','M_over_M0_smooth','Removal_spectrum_smooth'});
        fig.UserData.results.AFDemagLevelMarkers = table([0.75;0.25],[AF75;AF25], ...
            'VariableNames',{'M_over_M0_level','PeakAF_mT'});
        afPeakTable = intervalTable(afIntervals,'AF_mT');
        afPeakTable.Removal_pct_M0 = intervalRemovalPctVector(afIntervals,AFspline,MremSpline);
        fig.UserData.results.AFDemagPeaks = afPeakTable;
        afMainTable = intervalTable(afInterval,'AF_mT');
        afMainTable.Removal_pct_M0 = intervalRemovalPctVector(afInterval,AFspline,MremSpline);
        fig.UserData.results.AFDemagInterval = afMainTable;
        resid = Mrem(end);
        peakTxt = firstPeakText(peakAF,'mT');
        mainRemovalPct = intervalRemovalPercent(afInterval,AFspline,MremSpline);
        setResults(resAF,{ ...
            sprintf('Bulk MDF: %.1f mT',MDF), ...
            sprintf('M/M0=0.75 at: %.1f mT | 0.25 at: %.1f mT',AF75,AF25), ...
            sprintf('Residual at max AF: %.3f M/M0',resid), ...
            ['Main removal peak: ' peakTxt], ...
            ['Main removal interval: ' intervalText(afInterval,'mT')], ...
            sprintf('Removal across main interval: %s of M0',percentText(mainRemovalPct)), ...
            sprintf('Peak_scale_rel (AF removal): %.4g (pre-normalization max of the smoothed -dM/dAF; compare across mixtures)',af_peak_scale), ...
            'Interval rule: second-derivative zero crossings around derivative peak', ...
            'Status: scalar M/M0 model (no vector analysis)'});
    end

    function updateThermalDemag(S)
        [Mrem,spec,T50,comp,MremGeol,T50_natural] = modelThermalDemag(S,S.Tdemag_C);
        [Tspline,MremSpline,specSpline,peakT,peakSpec,tInterval,tIntervals,thermal_peak_scale] = smoothDerivativeSpectrum(S.Tdemag_C,Mrem,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts);
        cla(axTherm1);
        hStep = plot(axTherm1,S.Tdemag_C,Mrem,'ko-','LineWidth',1.6,'MarkerSize',4); hold(axTherm1,'on');
        hSpline = plot(axTherm1,Tspline,MremSpline,'Color',[0 0.31 0.62],'LineWidth',2);
        yline(axTherm1,0.5,':'); if isfinite(T50), xline(axTherm1,T50,'r--','T50'); end
        if ~isempty(peakT)
            peakM = interp1(Tspline,MremSpline,peakT,'linear','extrap');
            plot(axTherm1,peakT,peakM,'rs','MarkerFaceColor','y','MarkerSize',6,'LineStyle','none');
            for pp = 1:numel(peakT)
                xline(axTherm1,peakT(pp),'r:','d1 peak','LabelOrientation','aligned');
                text(axTherm1,peakT(pp),peakM(pp),sprintf(' %.0f C, %.2f',peakT(pp),peakM(pp)), ...
                    'FontSize',10,'Color',[0.45 0 0],'VerticalAlignment','bottom');
            end
        else
            peakM = [];
        end
        addThermalMarkers(axTherm1,'thermal_demag');
        hold(axTherm1,'off'); grid(axTherm1,'on'); ylim(axTherm1,[0 max(1.05,1.05*max(Mrem))]);   % Steps below 20 C can exceed 1
        legend(axTherm1,[hStep hSpline],{'experimental steps','Spline+Gaussian smooth'},'Location','southwest');
        xlabel(axTherm1,'Temperature (deg C)'); ylabel(axTherm1,'M/M0');
        title(axTherm1,sprintf('Thermal demag, T50 = %.1f deg C | TD-48 check <=%.0f deg C',T50,fig.UserData.instrumentRegistry.TD48.temperature_C_max_nominal));

        cla(axTherm2);
        hDiscrete = plot(axTherm2,S.Tdemag_C,spec,'o-','Color',[0.45 0.45 0.45], ...
            'LineWidth',1.1,'MarkerSize',4); hold(axTherm2,'on');
        hCont = plot(axTherm2,Tspline,specSpline,'Color',[0 0.31 0.62],'LineWidth',2);
        addThermalMarkers(axTherm2,'thermal_demag');
        addSpectrumPeakLabels(axTherm2,peakT,peakSpec,'deg C');
        hold(axTherm2,'off');
        xlabel(axTherm2,'Temperature (deg C)'); ylabel(axTherm2,'Unblocking spectrum');
        grid(axTherm2,'on');
        ylim(axTherm2,[0 1.08]);
        legend(axTherm2,[hDiscrete hCont],{'step derivative','Spline+Gaussian derivative'},'Location','southwest');
        title(axTherm2,sprintf('Unblocking spectrum | TD-48 check <=%.0f deg C',fig.UserData.instrumentRegistry.TD48.temperature_C_max_nominal));

        fig.UserData.results.ThermalDemag = table(S.Tdemag_C,Mrem,spec,'VariableNames',{'Temperature_C','M_over_M0','Unblocking_spectrum'});
        fig.UserData.results.ThermalDemagSpline = table(Tspline,MremSpline,specSpline, ...
            'VariableNames',{'Temperature_C','M_over_M0_smooth','Unblocking_spectrum_smooth'});
        if isempty(peakT)
            fig.UserData.results.ThermalDemagPeakPoints = table([],[], 'VariableNames',{'Temperature_C','M_over_M0_smooth'});
        else
            fig.UserData.results.ThermalDemagPeakPoints = table(peakT(:),peakM(:), 'VariableNames',{'Temperature_C','M_over_M0_smooth'});
        end
        fig.UserData.results.ThermalDemagPeaks = intervalTable(tIntervals,'Temperature_C');
        fig.UserData.results.ThermalDemagInterval = intervalTable(tInterval,'Temperature_C');

        % Natural-equivalent curve and T50 come from
        % the same K(T) kernel evaluated at Tobs_geol = 1e5 yr.
        % The ratio
        % ln(Tobs_geol/tau0)/ln(Tobs_lab/tau0) is still reported because it
        % is the quantity that sets the separation of the two curves.
        tau0_ref = 1e-9;                                % s (SD reference)
        lnLab    = max(log(S.Tobs_thermal_s/tau0_ref),1);
        lnGeol   = max(log(S.Tobs_geol_s   /tau0_ref),1);
        pullaiah_ratio = lnGeol / lnLab;
        fig.UserData.results.ThermalDemagPullaiah = table(S.Tobs_thermal_s, S.Tobs_geol_s, pullaiah_ratio, T50, T50_natural, ...
            'VariableNames',{'Tobs_lab_s','Tobs_geol_s','Pullaiah_ratio','T50_lab_C','T50_natural_equiv_C'});
        fig.UserData.results.ThermalDemagNaturalEquivalent = table(S.Tdemag_C,Mrem,MremGeol, ...
            'VariableNames',{'Temperature_C','M_over_M0_lab_hold','M_over_M0_1e5yr_hold'});
        if isempty(comp)
            fig.UserData.results.ThermalDemagCarriers = table({},[],[],[], ...
                'VariableNames',{'Mineral','NRM_share','Tb50_lab_C','Tb50_1e5yr_C'});
            carrierText = 'none';
        else
            fig.UserData.results.ThermalDemagCarriers = table({comp.name}',[comp.nrmShare]',[comp.Tb50_lab_C]',[comp.Tb50_geol_C]', ...
                'VariableNames',{'Mineral','NRM_share','Tb50_lab_C','Tb50_1e5yr_C'});
            [~,ord] = sort([comp.nrmShare],'descend');
            parts = cell(1,numel(ord));
            for kk = 1:numel(ord)
                c = comp(ord(kk));
                parts{kk} = sprintf('%s %.0f C (%.0f%% NRM)',c.name,c.Tb50_lab_C,100*c.nrmShare);
            end
            carrierText = strjoin(parts,'; ');
        end

        setResults(resTherm,{ ...
            sprintf('Bulk T50 (lab, %g min plateau): %.1f deg C',S.Tobs_thermal_s/60,T50), ...
            sprintf('T50 natural-equivalent (10^5 yr hold): %.1f deg C',T50_natural), ...
            sprintf('Pullaiah ratio ln(Tobs_geol/tau0)/ln(Tobs_lab/tau0) = %.2f (tau0 = 1e-9 s)',pullaiah_ratio), ...
            ['Median Tb per carrier (lab hold): ' carrierText], ...
            sprintf('Residual at max T: %.3f M/M0',Mrem(end)), ...
            ['Main unblocking peak: ' firstPeakText(peakT,'deg C')], ...
            ['Peak point(s): ' thermalPeakPointText(peakT,peakM)], ...
            ['Main unblocking interval: ' intervalText(tInterval,'deg C')], ...
            sprintf('Peak_scale_rel (unblocking): %.4g (pre-normalization max of the smoothed -dM/dT; compare across mixtures)',thermal_peak_scale), ...
            sprintf('M0 = modeled NRM at %g deg C (first point = 1 when the first step is %g deg C)',S.tempC_ref,S.tempC_ref), ...
            'Status: K(T) Pullaiah blocking over grain-size distributions; alteration simplified'});
    end

    function updateFullChiT(S)
        [Tfull,chiHeat,chiCool,deriv,parts] = modelFullChiT(S,Tlow_C,Thigh_C);
        % Compute smoothed derivatives for BOTH heating
        % and cooling curves so alteration/irreversibility peaks that appear
        % only on the cool-down leg get their own peak markers.
        % Compute the bulk-heat derivative first and
        % capture its pre-normalization max as a shared amplitude scale;
        % feed that scale to (a) the cooling derivative and (b) each of the
        % three mineral-group derivatives so all curves live on the same
        % relative amplitude. The result: cool peaks sit at their true
        % relative height (may be small when the alteration is weak) and
        % mineral-group derivatives make each group's contribution to the
        % bulk peak visible in amplitude, not just position.
        [TchiDeriv,chiDerivSmoothHeat,posT_h,posY_h,negT_h,negY_h,posChiIntervalsHeat,negChiIntervalsHeat,heatScale] = ...
            smoothSignedDerivative(Tfull,chiHeat,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts);
        if ~isfinite(heatScale) || heatScale <= 0, heatScale = 1; end
        [~,chiDerivSmoothCool,posT_c,posY_c,negT_c,negY_c,posChiIntervalsCool,negChiIntervalsCool,coolScaleRaw] = ...
            smoothSignedDerivative(Tfull,chiCool,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts,heatScale);
        % Mineral-group component derivatives, all on the shared heatScale.
        [~,dMagSmooth,~,~,~,~,~,~,~] = smoothSignedDerivative(Tfull,parts.magnetite,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts,heatScale);
        [~,dHardSmooth,~,~,~,~,~,~,~] = smoothSignedDerivative(Tfull,parts.hard,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts,heatScale);
        [~,dParaSmooth,~,~,~,~,~,~,~] = smoothSignedDerivative(Tfull,parts.paraDia,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts,heatScale);

        cla(axChiT1);
        plot(axChiT1,Tfull,chiHeat,'k','LineWidth',2); hold(axChiT1,'on');
        plot(axChiT1,Tfull,chiCool,'r--','LineWidth',1.5);
        addThermalMarkers(axChiT1,'full_chit');
        hold(axChiT1,'off'); grid(axChiT1,'on');
        xlabel(axChiT1,'Temperature (deg C)');
        ylabel(axChiT1,'Relative chi');
        legend(axChiT1,{'Heating/warming','Cooling'},'Location','best');
        title(axChiT1,sprintf('Conceptual stitched CS-L + CS4 chi(T) | CS-L %.0f to 0 deg C; CS4 <=%.0f deg C',fig.UserData.instrumentRegistry.CSL.temperature_C_min,fig.UserData.instrumentRegistry.CS4.temperature_C_max));

        cla(axChiT2);
        hHeat = plot(axChiT2,TchiDeriv,chiDerivSmoothHeat,'k','LineWidth',1.8); hold(axChiT2,'on');
        hCool = plot(axChiT2,TchiDeriv,chiDerivSmoothCool,'--','Color',[0.75 0 0],'LineWidth',1.6);
        % Mineral-group *derivatives* (not raw chi) on the
        % shared heatScale. Line style is dotted so they read as secondary
        % curves under the bulk heat/cool derivatives.
        hMag  = plot(axChiT2,TchiDeriv,dMagSmooth,':','Color',[0.30 0.30 0.30],'LineWidth',1.2);
        hHard = plot(axChiT2,TchiDeriv,dHardSmooth,':','Color',[0.55 0.30 0.20],'LineWidth',1.2);
        hPara = plot(axChiT2,TchiDeriv,dParaSmooth,':','Color',[0.20 0.35 0.60],'LineWidth',1.2);
        addThermalMarkers(axChiT2,'full_chit');
        % Heating peaks: existing black labels.
        addSignedPeakLabels(axChiT2,posT_h,posY_h,negT_h,negY_h,'deg C');
        % Cool-curve peak markers in red with "(cool)" suffix.
        if ~isempty(posT_c)
            plot(axChiT2,posT_c,posY_c,'^','Color',[0.75 0 0],'MarkerFaceColor',[0.85 0.20 0.20],'MarkerSize',6,'LineStyle','none');
            for pp = 1:numel(posT_c)
                text(axChiT2,posT_c(pp),posY_c(pp), ...
                    sprintf('  %.0f C (cool)',posT_c(pp)), ...
                    'FontSize',9,'Color',[0.55 0 0],'VerticalAlignment','bottom');
            end
        end
        if ~isempty(negT_c)
            plot(axChiT2,negT_c,negY_c,'v','Color',[0.75 0 0],'MarkerFaceColor',[0.85 0.20 0.20],'MarkerSize',6,'LineStyle','none');
            for pp = 1:numel(negT_c)
                text(axChiT2,negT_c(pp),negY_c(pp), ...
                    sprintf('  %.0f C (cool)',negT_c(pp)), ...
                    'FontSize',9,'Color',[0.55 0 0],'VerticalAlignment','top');
            end
        end
        hold(axChiT2,'off'); grid(axChiT2,'on');
        xlabel(axChiT2,'Temperature (deg C)');
        ylabel(axChiT2,'-d chi / dT (heating & cooling) + components');
        legend(axChiT2,[hHeat hCool hMag hHard hPara], ...
            {'Heating derivative','Cooling derivative','magnetite-group (heat)','hard minerals (heat)','para+dia (heat)'}, ...
            'Location','best');
        title(axChiT2,sprintf('Heating (black) and cooling (red) derivatives | CS4 <=%.0f deg C',fig.UserData.instrumentRegistry.CS4.temperature_C_max));

        % Quantify heat vs cool derivative difference so students can
        % track alteration strength without eyeballing the plot.
        derivDiff = mean(abs(chiDerivSmoothHeat - chiDerivSmoothCool),'omitnan');

        fig.UserData.results.FullRangeChiT = table(Tfull,chiHeat,chiCool,deriv, ...
            'VariableNames',{'Temperature_C','chi_heating_rel','chi_cooling_rel','minus_dchi_dT_raw'});
        fig.UserData.results.FullRangeChiT_SmoothDerivative = table(TchiDeriv,chiDerivSmoothHeat,chiDerivSmoothCool,dMagSmooth,dHardSmooth,dParaSmooth, ...
            'VariableNames',{'Temperature_C','minus_dchi_dT_heat_smooth','minus_dchi_dT_cool_smooth','minus_dchi_dT_magnetite_group_smooth','minus_dchi_dT_hard_smooth','minus_dchi_dT_paraDia_smooth'});
        fig.UserData.results.FullRangeChiTPeaks = signedPeakTable(posT_h,posY_h,negT_h,negY_h, ...
            'Temperature_C','minus_dchi_dT_heat');
        fig.UserData.results.FullRangeChiTPeaksCool = signedPeakTable(posT_c,posY_c,negT_c,negY_c, ...
            'Temperature_C','minus_dchi_dT_cool');
        fig.UserData.results.FullRangeChiT_PosPeakIntervals = intervalTable(posChiIntervalsHeat,'Temperature_C');
        fig.UserData.results.FullRangeChiT_NegPeakIntervals = intervalTable(negChiIntervalsHeat,'Temperature_C');
        fig.UserData.results.FullRangeChiT_PosPeakIntervalsCool = intervalTable(posChiIntervalsCool,'Temperature_C');
        fig.UserData.results.FullRangeChiT_NegPeakIntervalsCool = intervalTable(negChiIntervalsCool,'Temperature_C');
        irr = mean(abs(chiCool-chiHeat),'omitnan');
        % Pre-normalization peak amplitude of the bulk heat
        % derivative in relative-model units. Compare across mixtures.
        coolRatio = NaN;
        if isfinite(coolScaleRaw) && coolScaleRaw > 0 && heatScale > 0
            coolRatio = coolScaleRaw / heatScale;
        end
        setResults(resChiT,{ ...
            'Stitch: conceptual CS-L + CS4 scaling', ...
            ['Heating derivative peaks: ' signedPeakSummary(posT_h,negT_h,'deg C')], ...
            ['Cooling derivative peaks: ' signedPeakSummary(posT_c,negT_c,'deg C')], ...
            sprintf('Mean heating-cooling chi difference: %.3f rel.',irr), ...
            sprintf('Mean heating-cooling -dchi/dT difference: %.3f rel.',derivDiff), ...
            sprintf('Peak_scale_rel (heating): %.4g (pre-normalization max of the smoothed derivative; changes with mixture, compare across presets)',heatScale), ...
            sprintf('Cool/heat peak ratio: %.3f (1 = fully reversible; <1 = alteration reduces the transition; >1 = new phase formed on heating)',coolRatio), ...
            'Interpretation aid: peaks that appear on the cool curve but not on heat (or shifted in T) usually indicate irreversible mineralogical change during heating (maghemite -> hematite, sulfide oxidation, goethite dehydration, etc.).', ...
            'Mineral-group dotted lines are smoothed derivatives on the same amplitude scale as the bulk-heat curve; their amplitude reflects each group''s contribution to each peak.', ...
            'Markers: cited references; not automatic mineral IDs'});
    end

    function updateMT(S)
        [Tmt,Mht,Mlt,deriv] = modelMT(S,S.Tmt_high_C,Tmt_low_C);
        [TmtDeriv,mtDerivSmooth,posT,posY,negT,negY,posMTIntervals,negMTIntervals,mt_peak_scale] = smoothSignedDerivative(Tmt,Mht,'linear','negative',S.smoothHalfWidth,S.smoothSigmaPts);
        cla(axMT1);
        plot(axMT1,Tmt,Mht,'k','LineWidth',2); hold(axMT1,'on');
        plot(axMT1,Tmt,Mlt,'b--','LineWidth',1.4);
        addThermalMarkers(axMT1,'mt');
        hold(axMT1,'off'); grid(axMT1,'on');
        xlabel(axMT1,'Temperature (deg C)');
        ylabel(axMT1,'Relative M');
        legend(axMT1,{'combined M(T)','low-T segment (liquid nitrogen)'},'Location','best');
        title(axMT1,sprintf('VFTB M(T): B=%.0f mT | low-T from %.0f deg C | high-T %.0f-%.0f deg C',S.mtField_mT,min(Tmt),min(S.Tmt_high_C),max(S.Tmt_high_C)));

        cla(axMT2);
        plot(axMT2,TmtDeriv,mtDerivSmooth,'k','LineWidth',1.8); hold(axMT2,'on');
        addThermalMarkers(axMT2,'mt');
        addSignedPeakLabels(axMT2,posT,posY,negT,negY,'deg C');
        hold(axMT2,'off');
        xlabel(axMT2,'Temperature (deg C)');
        ylabel(axMT2,'-dM/dT');
        grid(axMT2,'on');
        title(axMT2,sprintf('M(T) derivative | entered high-T steps: %d',numel(S.Tmt_high_C)));

        fig.UserData.results.VFTB_MT = table(Tmt,Mht,Mlt,deriv,'VariableNames',{'Temperature_C','M_highT_rel','M_lowT_rel','minus_dM_dT_raw'});
        fig.UserData.results.VFTB_MT_SmoothDerivative = table(TmtDeriv,mtDerivSmooth,'VariableNames',{'Temperature_C','minus_dM_dT_smooth'});
        fig.UserData.results.VFTB_MTPeaks = signedPeakTable(posT,posY,negT,negY, ...
            'Temperature_C','minus_dM_dT');
        fig.UserData.results.VFTB_MT_PosPeakIntervals = intervalTable(posMTIntervals,'Temperature_C');
        fig.UserData.results.VFTB_MT_NegPeakIntervals = intervalTable(negMTIntervals,'Temperature_C');
        fig.UserData.results.VFTB_MTSummary = table(S.mtField_mT,min(S.Tmt_high_C),max(S.Tmt_high_C),numel(S.Tmt_high_C),Mht(end), ...
            'VariableNames',{'field_mT','highT_min_C','highT_max_C','n_highT_steps','residual_M_at_maxT_rel'});
        if S.mtField_mT <= fig.UserData.instrumentRegistry.VFTB.field_mT_max_electromagnet
            fieldStatus = 'inside LAMP electromagnet field limit';
        else
            fieldStatus = 'exceeds LAMP VFTB electromagnet field limit';
        end
        setResults(resMT,{ ...
            sprintf('Inducing field: %.0f mT (%s)',S.mtField_mT,fieldStatus), ...
            sprintf('High-T steps: %.0f to %.0f deg C (%d steps)',min(S.Tmt_high_C),max(S.Tmt_high_C),numel(S.Tmt_high_C)), ...
            'LAMP VFTB limits: 1000 mT; -180 deg C (liquid nitrogen) to 800 deg C.', ...
            sprintf('Verwey step of magnetite at this field: about %.0f %%',100*verweyInFieldDrop(S.mtField_mT*1e-3,P(1).VerweyAmp)), ...
            ['Derivative peaks: ' signedPeakSummary(posT,negT,'deg C')], ...
            sprintf('Residual at max T: %.3f rel.',Mht(end)), ...
            sprintf('Peak_scale_rel (M(T) derivative): %.4g (pre-normalization max; compare across mixtures)',mt_peak_scale), ...
            'Status: relative M(T); low/high segments separated' });
    end

    function updateLowrie(S)
        [soft,medium,hard,total,axisFractions,axisWindowFractions] = modelLowrie3Axis(S,S.LowrieTdemag_C);
        cla(axLowrie1);
        plot(axLowrie1,S.LowrieTdemag_C,soft,'b-o','LineWidth',1.6,'MarkerSize',4); hold(axLowrie1,'on');
        plot(axLowrie1,S.LowrieTdemag_C,medium,'g-o','LineWidth',1.6,'MarkerSize',4);
        plot(axLowrie1,S.LowrieTdemag_C,hard,'r-o','LineWidth',1.6,'MarkerSize',4);
        plot(axLowrie1,S.LowrieTdemag_C,total,'k-','LineWidth',2);
        addThermalMarkers(axLowrie1,'lowrie');
        hold(axLowrie1,'off'); grid(axLowrie1,'on'); ylim(axLowrie1,[0 max(1.05,1.05*max(total))]);
        legend(axLowrie1,{'soft-axis 100 mT','medium-axis 400 mT','hard-axis 2.7 T','total'},'Location','southwest');
        title(axLowrie1,sprintf('Lowrie IRM thermal demag | fields 100 / 400 / %.0f mT | T <=%.0f deg C',fig.UserData.instrumentRegistry.IM1030.pulse_mT_max,fig.UserData.instrumentRegistry.TD48.temperature_C_max_nominal));
        xlabel(axLowrie1,'Temperature (deg C)'); ylabel(axLowrie1,'Axis component / initial total');

        keyT = [300 350 580 675];
        keyLabels = {'Initial','300 C','350 C','580 C','675 C'};
        keyVals = nan(numel(keyLabels),3);
        keyVals(1,:) = axisFractions(:)';
        for kk = 1:numel(keyT)
            keyVals(kk+1,:) = [interpSafe(S.LowrieTdemag_C,soft,keyT(kk)), ...
                               interpSafe(S.LowrieTdemag_C,medium,keyT(kk)), ...
                               interpSafe(S.LowrieTdemag_C,hard,keyT(kk))];
        end
        cla(axLowrie2);
        hb = bar(axLowrie2,keyVals','grouped');
        axLowrie2.XTick = 1:3;
        axLowrie2.XTickLabel = {'soft','medium','hard'};
        ylabel(axLowrie2,'Fraction of initial total');
        grid(axLowrie2,'on');
        legend(axLowrie2,hb,keyLabels,'Location','best');
        title(axLowrie2,'Axis fractions: initial and residuals at key T markers');

        fig.UserData.results.Lowrie3AxisIRM = table(S.LowrieTdemag_C,soft,medium,hard,total, ...
            'VariableNames',{'Temperature_C','Soft_100mT','Medium_400mT','Hard_2700mT','Total'});
        lowrieStages = string(keyLabels(:));
        lowrieTemps = [NaN; keyT(:)];
        fig.UserData.results.LowrieKeyTemperatureSummary = table(lowrieStages,lowrieTemps,keyVals(:,1),keyVals(:,2),keyVals(:,3),sum(keyVals,2,'omitnan'), ...
            'VariableNames',{'Stage','Temperature_C','Soft_100mT','Medium_400mT','Hard_2700mT','Total'});
        hard580 = keyVals(4,3);
        med300 = keyVals(2,2); med350 = keyVals(3,2);
        if isfinite(med300) && isfinite(med350)
            medLossText = sprintf('%.3f of M0',max(0,med300-med350));
        else
            medLossText = 'not resolved by step range';
        end
        if isfinite(hard580)
            hard580Text = sprintf('%.3f of M0',hard580);
        else
            hard580Text = 'not resolved by step range';
        end
        setResults(resLowrie,{ ...
            sprintf('Initial soft/medium/hard: %.1f / %.1f / %.1f %%',100*axisFractions), ...
            sprintf('Scalar coercivity windows would give: %.1f / %.1f / %.1f %% (difference = orthogonal-axis leakage)',100*axisWindowFractions), ...
            ['Medium-axis loss 300-350 C: ' medLossText], ...
            ['Hard-axis residual at 580 C: ' hard580Text], ...
            sprintf('Hard-axis residual at max T: %.3f',hard(end)), ...
            sprintf('Total residual at max T: %.3f',total(end)), ...
            sprintf('Lowrie thermal steps: %.0f to %.0f deg C (%d steps)',min(S.LowrieTdemag_C),max(S.LowrieTdemag_C),numel(S.LowrieTdemag_C)), ...
            sprintf('Thermal kernel: shared with Tab 8 (K(T) Pullaiah blocking, %g min plateau); M0 = 3-axis IRM at %g deg C',S.Tobs_thermal_s/60,S.tempC_ref), ...
            'Status: fractional CLG coercivity-window proxy (100/400/IM-10-30 fields)'});
    end

    function updateFORC(S)
        [Bc,Bu,Z] = modelFORCConcept(S);
        cla(axFORC1);
        contourf(axFORC1,Bc,Bu,Z,18,'LineColor','none');
        colorbar(axFORC1);
        xlabel(axFORC1,'Coercivity Bc (mT)');
        ylabel(axFORC1,'Interaction field Bu (mT)');
        title(axFORC1,'Conceptual only: not a measured FORC distribution');
        fig.UserData.results.FORCconcept = table(repmat(Bc(:),numel(Bu),1),repelem(Bu(:),numel(Bc)),Z(:), ...
            'VariableNames',{'Bc_mT','Bu_mT','Conceptual_density'});
        [~,iMax] = max(Z(:)); [iu,ic] = ind2sub(size(Z),iMax);
        setResults(resFORC,{ ...
            'Status: conceptual/proxy map only', ...
            sprintf('Dominant Bc: %.1f mT',Bc(ic)), ...
            sprintf('Dominant Bu: %.1f mT',Bu(iu)), ...
            sprintf('Peak relative density: %.3f',Z(iu,ic)), ...
            'Measured FORCs: use the LAMP VFTB'});
    end

    function exportActiveCSV()
        key = activeTabKey();
        if ~isfield(fig.UserData,'results') || ~isfield(fig.UserData.results,key)
            uialert(fig,'No exportable table for the active tab.','Export');
            return;
        end
        T = fig.UserData.results.(key);
        defaultDir = preferredSessionFolder('exports',fullfile(appRoot(),'exports'));
        [file,path] = uiputfile({'*.csv','CSV file (*.csv)'},'Save active tab CSV',fullfile(defaultDir,[key '.csv']));
        if isequal(file,0), return; end
        outPath = fullfile(path,file);
        writetable(T,outPath);
        appendSessionLog('ExportActive','Exported active result table',outPath);
    end

    function exportAllCSVs()
        R = fig.UserData.results;
        keys = fieldnames(R);
        defaultDir = preferredSessionFolder('exports',fullfile(appRoot(),'exports'));
        folder = uigetdir(defaultDir,'Choose folder for CSV exports');
        if isequal(folder,0), return; end

        manifestKey = strings(0,1);
        manifestFile = strings(0,1);
        manifestRows = zeros(0,1);
        manifestCols = zeros(0,1);
        manifestVars = strings(0,1);
        manifestStatus = strings(0,1);

        for kk = 1:numel(keys)
            key = keys{kk};
            if istable(R.(key))
                fileName = [key '.csv'];
                outPath = fullfile(folder,fileName);
                try
                    writetable(R.(key),outPath);
                    manifestStatus(end+1,1) = "written"; %#ok<AGROW>
                catch ME
                    manifestStatus(end+1,1) = "write_error: " + string(ME.message); %#ok<AGROW>
                end
                manifestKey(end+1,1) = string(key); %#ok<AGROW>
                manifestFile(end+1,1) = string(fileName); %#ok<AGROW>
                manifestRows(end+1,1) = height(R.(key)); %#ok<AGROW>
                manifestCols(end+1,1) = width(R.(key)); %#ok<AGROW>
                manifestVars(end+1,1) = strjoin(string(R.(key).Properties.VariableNames),'; '); %#ok<AGROW>
            end
        end

        Manifest = table(manifestKey,manifestFile,manifestRows,manifestCols,manifestVars,manifestStatus, ...
            'VariableNames',{'ResultKey','FileName','Rows','Columns','TableVariables','Status'});
        writetable(Manifest,fullfile(folder,'ExportManifest.csv'));

        try
            S = getMixtureState();
            warningCount = 0;
            if isfield(S,'warnings') && ~isempty(S.warnings)
                warningCount = numel(S.warnings);
            end
            Wctx = fig.UserData.workspace;
            Summary = table( ...
                string(fig.UserData.version), ...
                string(datestr(now,'yyyy-mm-dd HH:MM:SS')), ...
                string(Wctx.userName), ...
                string(Wctx.projectName), ...
                string(fig.UserData.sessionName), ...
                string(Wctx.sessionID), ...
                string(class(fig)), ...
                string(S.abundanceBasis), ...
                height(mixTable.Data), ...
                warningCount, ...
                numel(keys), ...
                height(Manifest), ...
                'VariableNames',{'AppVersion','ExportTimestamp','UserName','ProjectName','SessionName','SessionID','UIClass','AbundanceBasis','MixtureRows','WarningCount','ResultKeysInMemory','TablesWritten'});
            writetable(Summary,fullfile(folder,'ExportSessionSummary.csv'));
        catch ME
            SummaryError = table(string(fig.UserData.version),string(datestr(now,'yyyy-mm-dd HH:MM:SS')),string(ME.message), ...
                'VariableNames',{'AppVersion','ExportTimestamp','SummaryError'});
            writetable(SummaryError,fullfile(folder,'ExportSessionSummary.csv'));
        end

        try
            fid = fopen(fullfile(folder,'ExportREADME.txt'),'w');
            if fid > 0
                fprintf(fid,'LAMP_M3E v6.6.0 export\n');
                fprintf(fid,'Version: %s\n',fig.UserData.version);
                fprintf(fid,'Export time: %s\n\n',datestr(now,'yyyy-mm-dd HH:MM:SS'));
                fprintf(fid,'ExportManifest.csv lists each written result table, its dimensions, and variable names.\n');
                fprintf(fid,'ExportSessionSummary.csv summarizes the active session/model state at export time.\n');
                fprintf(fid,'RunWarnings.csv, if present, contains validation/model warnings for the current configuration.\n');
                fprintf(fid,'Workspace user/project/session context is included when a v6 session is active.\n');
                fprintf(fid,'All modeled outputs remain forward-model/teaching aids unless calibrated with real measurements.\n');
                fclose(fid);
            end
        catch
            % Non-critical.
        end

        % Explicit post-export verification and folder feedback.
        reportFiles = {'ExportManifest.csv','ExportSessionSummary.csv','ExportREADME.txt'};
        reportStatus = strings(numel(reportFiles),1);
        for rr = 1:numel(reportFiles)
            if isfile(fullfile(folder,reportFiles{rr}))
                reportStatus(rr) = "created";
            else
                reportStatus(rr) = "missing";
            end
        end

        msgLines = [{sprintf('Export all finished. Folder: %s',folder)}, {''}, {'Report files:'}];
        for rr = 1:numel(reportFiles)
            msgLines{end+1} = sprintf('- %s: %s',reportFiles{rr},reportStatus(rr)); %#ok<AGROW>
        end
        msgLines{end+1} = '';
        msgLines{end+1} = sprintf('Result tables exported: %d',height(Manifest));

        status.Text = sprintf('Exported %d tables. Reports: %s, %s, %s',height(Manifest),reportFiles{:});
        status.FontColor = [0 0.45 0.1];
        appendSessionLog('ExportAll',sprintf('Exported %d result tables',height(Manifest)),folder);
        try
            uialert(fig,strjoin(msgLines,newline),'Export complete');
        catch
            % If uialert is unavailable or blocked, the status label still reports the result.
        end
    end

    function key = activeTabKey()
        selected = tg.SelectedTab;
        if isequal(selected,tabSize)
            key = 'GrainSizeDistribution';
        elseif isequal(selected,tabChi)
            key = 'Susceptibility';
        elseif isequal(selected,tabChiH)
            key = 'FieldDependentChi';
        elseif isequal(selected,tabAMS)
            key = 'AMS';
        elseif isequal(selected,tabLoop)
            key = 'Hysteresis';
        elseif isequal(selected,tabIRM)
            key = 'IRM';
        elseif isequal(selected,tabARM)
            key = 'ARM';
        elseif isequal(selected,tabAF)
            key = 'AFDemag';
        elseif isequal(selected,tabTherm)
            key = 'ThermalDemag';
        elseif isequal(selected,tabChiT)
            key = 'FullRangeChiT';
        elseif isequal(selected,tabMT)
            key = 'VFTB_MT';
        elseif isequal(selected,tabLowrie)
            key = 'Lowrie3AxisIRM';
        elseif isequal(selected,tabFORC)
            key = 'FORCconcept';
        else
            key = 'Susceptibility';
        end
    end

%% Model functions use nested scope for P, D, axes and controls

    function yi = interpSafe(x,y,xi)
        x = x(:); y = y(:);
        if isempty(x) || isempty(y) || ~isfinite(xi) || xi < min(x) || xi > max(x)
            yi = NaN;
        else
            yi = interp1(x,y,xi,'linear','extrap');
        end
    end

    function [chiFreq,C] = modelFrequencyChi(S,f)
        f = f(:);
        chiSP = zeros(size(f)); chiFerri = zeros(size(f)); chiPara = zeros(size(f)); chiDia = zeros(size(f));
        for ii = 1:numel(P)
            for dd = 1:7
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                if w <= 0, continue; end
                amp = w*kappaOf(P(ii),dd);
                if dd == 1
                    % Chi(f) SP dispersion is handled per
                    % frequency by the Debye factor below; the implicit
                    % observation time is Tobs(f) = 1/(2 pi f), so the tau
                    % returned by neelBrownRelaxation is the size-controlled
                    % relaxation time only. Tobs passed here does not affect
                    % tau (it only affects stableFactor, which we discard).
                    % Debye factor averaged over the SP
                    % component's own size distribution (row lognormal x SP
                    % window), not evaluated at the row median size.
                    [xsSP,wsSP] = domainSizeDistribution(S,ii,1);
                    [tauSP,~,~] = neelBrownRelaxation(xsSP,P(ii),S.tempC_ref,S.Tobs_s_ref);
                    tauSP = tauSP(:); wsSP = wsSP(:)./max(sum(wsSP),eps);
                    % Blocked/unblocked susceptibility ratio of a uniaxial
                    % grain: chi_SD/chi_SP = kB*T/(K*V) (Neel 1949; Egli
                    % 2009), i.e. 1/ln(tau/tau0).
                    KVkT = max(log(tauSP./P(ii).tau0_s),1);
                    rBlk = 1./KVkT;
                    deb = zeros(size(f));
                    for kf = 1:numel(f)
                        deb(kf) = sum(wsSP.*(rBlk + (1 - rBlk)./(1 + (2*pi*f(kf)*tauSP).^2)));
                    end
                    qRel = P(ii).spRelaxShare;
                    chiSP = chiSP + amp.*((1 - qRel) + qRel*deb);
                elseif dd >= 2 && dd <= 5
                    % Blocked grains are frequency-independent between
                    % 465 and 4650 Hz (Dearing et al. 1996); was -1.2 %/decade.
                    chiFerri = chiFerri + amp.*ones(size(f));
                elseif dd == 6
                    chiPara = chiPara + w*max(P(ii).chiAmp,0).*ones(size(f));
                elseif dd == 7
                    chiDia = chiDia - w*abs(P(ii).chiAmp).*ones(size(f));
                end
            end
        end
        chiFreq = S.orientationFactor*(chiSP + chiFerri) + chiPara + chiDia;
        scale = max(abs(chiFreq));
        if scale <= 0, scale = 1; end
        C.kappaScale = scale;   % ChiFreq*kappaScale = volume susceptibility (SI)
        chiFreq = chiFreq./scale;
        C.SP = chiSP./scale;
        C.ferri = S.orientationFactor*chiFerri./scale;
        C.para = chiPara./scale;
        C.dia = chiDia./scale;
    end

    function [chiField,MField,parts] = modelFieldChi(S,H)
        H = H(:);
        chiSP = zeros(size(H)); chiFerri = zeros(size(H)); chiPara = zeros(size(H)); chiDia = zeros(size(H));
        for ii = 1:numel(P)
            for dd = 1:7
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                if w <= 0, continue; end
                amp = w*kappaOf(P(ii),dd);
                if dd == 1
                    % Langevin chord susceptibility M/H =
                    % chi0*3L(x)/x, x = mu0*m*H/(kB*T), m = Ms*V, averaged
                    % over the SP size distribution (volume-weighted, since
                    % chi0 of a grain scales with V).
                    [xsSP,wsSP] = domainSizeDistribution(S,ii,1);
                    Vsp = (pi/6)*(xsSP(:)*1e-9).^3;
                    wv = wsSP(:).*Vsp; wv = wv./max(sum(wv),eps);
                    mSP = P(ii).Ms_kAm*1000*Vsp;
                    kTsp = 1.380649e-23*(S.tempC_ref + 273.15);
                    shapeSP = zeros(size(H));
                    for kh = 1:numel(H)
                        shapeSP(kh) = sum(wv.*langevinChordRatio(mu0*mSP*H(kh)/kTsp));
                    end
                    chiSP = chiSP + amp.*((1 - P(ii).spRelaxShare) + P(ii).spRelaxShare*shapeSP);
                elseif dd >= 2 && dd <= 5
                    % Rayleigh law for wall-bearing grains,
                    % calibrated to the field-dependence parameter kHd.
                    dComp = S.dEffNm(ii,dd);
                    if ~isfinite(dComp), dComp = S.sizeNm(ii); end
                    betaR = rayleighBetaFromKHd(rayleighKHd(P(ii).name,dd,dComp,P(ii).tmX));
                    chiFerri = chiFerri + amp.*(1 + betaR*rayleighHeff(H));
                elseif dd == 6
                    chiPara = chiPara + w*max(P(ii).chiAmp,0).*ones(size(H));
                elseif dd == 7
                    chiDia = chiDia - w*abs(P(ii).chiAmp).*ones(size(H));
                end
            end
        end
        chiField = S.orientationFactor*(chiSP + chiFerri) + chiPara + chiDia;
        MField = chiField.*H;
        scale = max(abs(chiField));
        if scale <= 0, scale = 1; end
        chiField = chiField./scale;
        MField = MField./max(abs(MField)+eps);
        parts.SP = S.orientationFactor*chiSP./scale;
        parts.ferri = S.orientationFactor*chiFerri./scale;
        parts.para = chiPara./scale;
        parts.dia = chiDia./scale;
    end

    function [K1,K2,K3,Pj,Tshape,thetaDeg,chiTheta,amsInfo] = modelAMS(S)
        % Domain-weighted tensor AMS. Each (mineral, domain)
        % component contributes w*kappa * T_c, with T_c a diagonal tensor in
        % sample axes (X, Y, Z) of mean 1 built from the grain-scale
        % principal susceptibilities (amsGrainTensor) and the degree of
        % preferred orientation Dalign (Anisotropy strength) for the chosen
        % fabric style. Subfabrics are accumulated for reporting.
        Dalign = min(max(S.anisStrength,0),0.95);   % Not 'D' (shared domain table)
        groups = {'MD/PSD ferri (normal)','SD + Hard ferri (inverse)','SP (normal)', ...
                  'Hematite/pyrrhotite (crystalline)','Paramagnetic silicate','Isotropic (dia, goethite, induced)'};
        Kg = zeros(numel(groups),3);
        for ii = 1:numel(P)
            for dd = 1:7
                wk = S.minFrac(ii)*S.domFrac(ii,dd)*kappaOf(P(ii),dd);
                if dd >= 6
                    wk = S.minFrac(ii)*S.domFrac(ii,dd)*P(ii).chiAmp;   % signed (dia < 0)
                end
                if wk == 0, continue; end
                if dd <= 5, wk = wk*S.orientationFactor; end
                [kg,grp] = amsGrainTensor(P(ii),dd,S.shapeID(ii),S.demagNmin(ii),S.demagNmid(ii),S.demagNmax(ii),S.shapeDeltaN(ii));
                kg = kg./mean(kg);
                switch S.fabric
                    case 'Lineation-dominated'
                        aligned = [kg(1), (kg(2)+kg(3))/2, (kg(2)+kg(3))/2];
                    case 'Foliation-dominated'
                        aligned = [(kg(1)+kg(2))/2, (kg(1)+kg(2))/2, kg(3)];
                    otherwise
                        aligned = kg;
                end
                Tc = (1 - Dalign)*ones(1,3) + Dalign*aligned;
                Kg(grp,:) = Kg(grp,:) + wk*Tc;
            end
        end
        Kxyz = sum(Kg,1);
        diaDominated = mean(Kxyz) < 0;
        if diaDominated, Kxyz = -Kxyz; end   % diamagnetic sample: |k| tensor
        Kxyz = max(Kxyz,eps);
        [Ks,ord] = sort(Kxyz,'descend');
        K = Ks./mean(Ks);
        K1 = K(1); K2 = K(2); K3 = K(3);
        logs = log(K);
        Pj = exp(sqrt(2*sum((logs-mean(logs)).^2)));
        Tshape = (2*log(K2)-log(K1)-log(K3))/max(log(K1)-log(K3),eps);
        axNames = {'X','Y','Z'};
        amsInfo.K1axis = axNames{ord(1)}; amsInfo.K3axis = axNames{ord(3)};
        % fabric type relative to the grain alignment (X = lineation, Z = pole to foliation)
        % X carries the grain long axes, Z the grain short axes; ties allowed
        tolK = 1e-3*mean(Kxyz);
        isMax = @(a) Kxyz(a) >= max(Kxyz) - tolK;
        isMin = @(a) Kxyz(a) <= min(Kxyz) + tolK;
        switch S.fabric
            case 'Lineation-dominated', ref = isMax(1); refInv = isMin(1);
            case 'Foliation-dominated', ref = isMin(3); refInv = isMax(3);
            otherwise,                  ref = isMax(1) && isMin(3); refInv = isMin(1) || isMax(3);
        end
        if Dalign <= 0 || Pj < 1.0005
            amsInfo.fabricType = 'isotropic (no preferred orientation)';
        elseif ref
            amsInfo.fabricType = 'normal (K1 along grain long axes, K3 along grain short axes)';
        elseif refInv
            amsInfo.fabricType = 'inverse (K1 and K3 swapped; SD grains dominate)';
        else
            amsInfo.fabricType = 'intermediate (K2 or K1 interchanged; normal + inverse mixed)';
        end
        if diaDominated, amsInfo.fabricType = [amsInfo.fabricType '; diamagnetic-dominated, axes of |k|']; end
        tot = sum(abs(mean(Kg,2)));
        amsInfo.groups = groups;
        amsInfo.share = 100*abs(mean(Kg,2))./max(tot,eps);
        amsInfo.groupPj = NaN(numel(groups),1);
        for gg = 1:numel(groups)
            kv = abs(Kg(gg,:));
            if all(kv > 0)
                lg = log(kv./mean(kv)); amsInfo.groupPj(gg) = exp(sqrt(2*sum((lg-mean(lg)).^2)));
            end
        end
        amsInfo.Kxyz = Kxyz; amsInfo.D = Dalign;
        thetaDeg = linspace(0,360,361)';
        th = deg2rad(thetaDeg - S.angleDeg);
        chiTheta = K1*cos(th).^2 + K3*sin(th).^2;
        chiTheta = chiTheta./mean(chiTheta);
    end

    function [Mmix,parts,hinfo] = modelHysteresis(S,H)
        % Self-consistent hysteresis. Every SP/SD/PSD/MD/
        % Hard component is described by the SAME cumulative log-Gaussian
        % switching-field distribution F_i(B) (Bhalf_i, DP_i) used by
        % modelIRM, modelAF and the Lowrie windows, split into
        %   irreversible part  Mrs_i = Ms_i * MrsMs(d)  (switches at B_k ~ F_i)
        %   reversible part    (Ms_i - Mrs_i) * tanh(B / (c * Bhalf_i))
        % (decomposition after Fabian & von Dobeneck 1997). Descending
        % major-loop branch from +Bmax:
        %   M_desc(B) = sum_i Mrs_i*[F_i(Bmax) - 2 F_i(|B|)]   (B < 0)
        %             = sum_i Mrs_i*F_i(Bmax)                  (B >= 0)
        %             + sum_i (Ms_i - Mrs_i)*tanh(B/(c Bhalf_i))
        % ascending branch M_asc(B) = -M_desc(-B). Hcr comes from the DC
        % demagnetization (backfield) of the same irreversible components
        % after the same maximum field Bmax, so Hc, Mrs/Ms and Hcr are all
        % derived from one set of distributions. F_i(Bmax) < 1 for hard
        % phases not saturated by the loop field (e.g. hematite at 1 T).
        % Ms_i = minFrac*domFrac*P.Mamp (no orientation factor: Ms is intrinsic
        % to the mineral and has no direction).
        H = H(:);
        B = H*mu0*1000;                                   % mT
        Bmax = max(abs(B));
        dirn = [B(2)-B(1); diff(B)];                      % >0 ascending, <=0 descending
        asc = dirn > 0;
        Bd = B; Bd(asc) = -B(asc);                        % evaluate descending branch at -B for ascending points
        negD = Bd < 0;
        backB = logspace(-1,log10(Bmax),500)';
        backRaw = zeros(size(backB));
        MrsSum = 0; MsSum = 0;
        parts.SP = zeros(size(H)); parts.SD = zeros(size(H)); parts.PSD = zeros(size(H));
        parts.MD = zeros(size(H)); parts.Hard = zeros(size(H)); parts.ParaDia = zeros(size(H));
        for ii = 1:numel(P)
            for dd = 1:7
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                if w <= 0, continue; end
                if dd <= 5
                    Ms_i = w*P(ii).Mamp;   % Ms has no direction
                    if Ms_i <= 0, continue; end
                    block = S.stableFrac(ii,dd);
                    r = min(0.95, P(ii).MrsMsDom(dd)*block*(1 + 0.20*S.shapeAnis(ii)));   % same factors as modelIRM amp
                    Bhalf = max(1,S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                    DP    = S.DPDom(ii,dd);
                    Fm    = clgCDF(Bmax,Bhalf,DP);
                    % Reversible saturation field from the
                    % calibrated susceptibility, so the loop's initial
                    % reversible slope equals kappa: Brev = mu0*Ms*(1-r)/kappa.
                    % For MD grains kappa ~ 1/N, which gives the classic
                    % MD relation Hc ~ N*Mrs (Dunlop & Ozdemir 1997).
                    kap = kappaOf(P(ii),dd);
                    if kap > 0
                        Brev = 1000*mu0*(P(ii).Ms_kAm*1000)*(1 - r)/kap;   % mT; intrinsic Ms in A/m
                    else
                        Brev = D.revFieldMult*Bhalf;
                    end
                    Brev = max(Brev,1);
                    irr = Ms_i*r*Fm*ones(size(Bd));
                    irr(negD) = Ms_i*r*(Fm - 2*clgCDF(-Bd(negD),Bhalf,DP));
                    Mdesc = irr + Ms_i*(1 - r)*tanh(Bd./Brev);
                    M = Mdesc; M(asc) = -Mdesc(asc);
                    backRaw = backRaw + Ms_i*r*(Fm - 2*clgCDF(backB,Bhalf,DP));
                    MrsSum = MrsSum + Ms_i*r*Fm;
                    MsSum  = MsSum + Ms_i;
                    switch dd
                        case 1, parts.SP   = parts.SP + M;
                        case 2, parts.SD   = parts.SD + M;
                        case 3, parts.PSD  = parts.PSD + M;
                        case 4, parts.MD   = parts.MD + M;
                        case 5, parts.Hard = parts.Hard + M;
                    end
                elseif dd == 6
                    parts.ParaDia = parts.ParaDia + w*max(P(ii).chiAmp,0)*H/1000;   % Kappa*H in kA/m, same units as Ms
                elseif dd == 7
                    parts.ParaDia = parts.ParaDia - w*abs(P(ii).chiAmp)*H/1000;
                end
            end
        end
        Mmix = parts.SP + parts.SD + parts.PSD + parts.MD + parts.Hard + parts.ParaDia;
        mx = max(abs(Mmix));
        if mx > 0
            fields = fieldnames(parts);
            for kk = 1:numel(fields)
                parts.(fields{kk}) = parts.(fields{kk})./mx;
            end
            Mmix = Mmix./mx;
        end
        hinfo.backB_mT = backB;
        if MrsSum > 0
            hinfo.back_norm = backRaw./MrsSum;            % 1 at B = 0 (remanence after Bmax)
        else
            hinfo.back_norm = zeros(size(backB));
        end
        hinfo.Hcr_mT = crossingX(backB,backRaw,0);        % NaN if < half of the remanence switches below Bmax
        hinfo.Bmax_mT = Bmax;
        hinfo.MrsMs_ferro = MrsSum/max(MsSum,eps);        % before para/dia slope
        hinfo.MsSum = MsSum;                              % Intrinsic Ms sum (Mamp units)
        hinfo.mx = max(mx,eps);                           % Loop normalization factor
    end

    function [IRM,gap,back,metrics] = modelIRM(S,B,Bback)
        B = B(:); Bback = Bback(:);
        IRMraw = zeros(size(B));
        BackRaw = zeros(size(Bback));
        total = 0;
        for ii = 1:numel(P)
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                block = S.stableFrac(ii,dd);
                amp = w*P(ii).Mamp*P(ii).MrsMsDom(dd)*block*(1 + 0.20*S.shapeAnis(ii));
                if amp <= 0, continue; end
                % Size-modulated coercivity multiplier.
                Bhalf = max(1,S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                DP = S.DPDom(ii,dd);
                acq = clgCDF(B,Bhalf,DP);
                rev = clgCDF(abs(Bback),Bhalf,DP);
                IRMraw = IRMraw + amp*acq;
                % The backfield starts from the IRM actually
                % reached at the highest acquisition field (F(Bsat) <= 1),
                % not from an assumed full saturation. Matters only for
                % hard phases not saturated by the IM-10-30 pulse.
                Fsat = clgCDF(max(B),Bhalf,DP);
                BackRaw = BackRaw + amp*(Fsat - 2*rev);
                total = total + amp;
            end
        end
        if total <= eps
            IRM = zeros(size(B)); gap = IRM; back = zeros(size(Bback));
            metrics = emptyIRMMetrics();
            return;
        end
        IRM = IRMraw./total;
        SIRM = max(IRM(end),eps);                          % IRM at the highest acquisition field
        back = BackRaw./total./SIRM;                       % IRM/SIRM, = 1 at zero backfield
        gap = gradient(IRM,log10(B));
        gap = gap./max(abs(gap)+eps);
        metrics.BhalfMix_mT = crossingX(B,IRM,0.5);
        metrics.Hcr_mT = abs(crossingX(Bback,back,0));
        IRMm300 = interp1(Bback,back,-300,'linear','extrap');
        % S-ratio = -IRM(-300)/SIRM and HIRM = (SIRM + IRM(-300))/2
        % with IRM(-300) signed (negative for soft remanence), as in
        % Roberts et al. (2020) eqs 1 and 3. back is already IRM/SIRM, so
        % the reported HIRM is HIRM/SIRM.
        metrics.Sratio = -IRMm300;
        metrics.HIRM = 0.5*(1 + IRMm300);
    end

    function metrics = emptyIRMMetrics()
        metrics.BhalfMix_mT = NaN;
        metrics.Hcr_mT = NaN;
        metrics.Sratio = NaN;
        metrics.HIRM = NaN;
    end

    function [ARM,pCenters,pARM,metrics] = modelARM(S,AF)
        AF = AF(:);
        ARMraw = zeros(size(AF));
        total = 0;
        carrierAmp = zeros(1,5); % SP/viscous, SD, PSD, MD, Hard
        Hbias_Apm = max(S.bias_uT,0)*1e-6/mu0;
        for ii = 1:numel(P)
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                block = S.stableFrac(ii,dd);
                % Absolute ARM (A/m per unit volume):
                % Mrs of the blocked grains x chiARM/SIRM x bias field.
                rARM = min(0.95, P(ii).MrsMsDom(dd)*block*(1 + 0.20*S.shapeAnis(ii)));   % as modelIRM
                amp = w*P(ii).Ms_kAm*1000*rARM*armEfficiency(P(ii).name,dd)*Hbias_Apm*S.shapeArmMult(ii);
                if amp <= 0, continue; end
                % ARM acquisition up to peak field AF activates
                % the grains whose switching field is below AF, i.e. the same
                % CLG distribution as IRM/AF/loop.
                Bhalf = max(1,S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                curve = clgCDF(AF,Bhalf,S.DPDom(ii,dd));
                cutoff = 1./(1 + exp((AF-S.armPeak_mT)/8));
                ARMraw = ARMraw + amp*curve.*(1 - 0.04*(1-cutoff));
                total = total + amp;
                carrierAmp(dd) = carrierAmp(dd) + amp;
            end
        end
        if total <= eps
            ARM = zeros(size(AF)); pARM = ARM; pCenters = AF;
            metrics.chiARM_over_chi = NaN; metrics.ARM_over_SIRM = NaN;
            metrics.ARM_Am2kg = 0; metrics.chiARM_m3kg = NaN; metrics.chiARM_over_SIRM_mA = NaN; metrics.perWhat = '';
            metrics.carrierPct = zeros(1,5); metrics.carrierAmp = zeros(1,5);
            return;
        end
        ARM = ARMraw./max(total,eps);
        pARM = max([ARM(1); diff(ARM)],0);
        pARM = pARM./max(pARM+eps);
        pCenters = AF;
        % ARM at the chosen AF peak in absolute units, and its
        % ratios to the SIRM and chi of the same mixture (absolute kernel).
        absA = absoluteMixtureProperties(S);
        ARMpeak_Am = total*interp1(AF,ARM,min(max(S.armPeak_mT,min(AF)),max(AF)));
        metrics.ARM_Am2kg = ARMpeak_Am/absA.rho_kgm3;
        metrics.chiARM_m3kg = metrics.ARM_Am2kg/max(Hbias_Apm,eps);
        metrics.ARM_over_SIRM = ARMpeak_Am/max(absA.SIRM_Am,eps);
        metrics.chiARM_over_SIRM_mA = metrics.ARM_over_SIRM/max(Hbias_Apm,eps);
        metrics.chiARM_over_chi = metrics.chiARM_m3kg/absA.chiLF_m3kg;
        metrics.perWhat = absA.perWhat;
        metrics.carrierAmp = carrierAmp;
        metrics.carrierPct = 100*carrierAmp./max(sum(carrierAmp),eps);
    end

    function [Mrem,spectrum,MDF] = modelAF(S,AF)
        % Uses the same cumulative log-Gaussian (CLG)
        % coercivity distribution as modelIRM, so AF demag and IRM acquisition
        % share one physical coercivity distribution per (mineral, domain)
        % component. The AF-demag curve is the *survival* function 1 - F(AF),
        % where F is the CLG CDF (Kruiver et al. 2001; Robertson & France 1994).
        AF = AF(:);
        M = zeros(size(AF));
        total = 0;
        for ii = 1:numel(P)
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                block = S.stableFrac(ii,dd);
                amp = w*P(ii).Mamp*P(ii).MrsMsDom(dd)*block;
                if amp <= 0, continue; end
                % Coercivity distribution identical to modelIRM (kept in sync
                % by construction).
                Bhalf = max(1, S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                DP    = S.DPDom(ii,dd);
                M = M + amp*(1 - clgCDF(AF, Bhalf, DP));
                total = total + amp;
            end
        end
        if total <= eps
            Mrem = zeros(size(AF)); spectrum = Mrem; MDF = NaN; return;
        end
        Mrem = M./total;
        spectrum = -gradient(Mrem,AF);
        spectrum(spectrum < 0) = 0;
        spectrum = spectrum./max(abs(spectrum)+eps);
        MDF = crossingX(AF,Mrem,0.5);
    end

    function A = absoluteMixtureProperties(S)
        % Absolute bulk properties of the mixture from the
        % calibrated mineral library. Table rows are treated as the whole
        % specimen; S.minFrac are volume fractions (Mass % is converted with
        % library densities; Relative model % is taken as volume %).
        % Volume quantities (A/m, SI) are divided by the mixture density to
        % give mass-specific values (Am2/kg, m3/kg).
        IR = fig.UserData.instrumentRegistry;
        A.rho_kgm3 = S.rhoMix_kgm3;
        MsV = 0; MrsLoopV = 0; SIRMV = 0; kHF = 0;
        Bloop_mT = max(abs(Hloop_Apm))*mu0*1000;
        Bsirm_mT = max(S.Birm_mT);
        for ii = 1:numel(P)
            for dd = 1:7
                phi = S.minFrac(ii)*S.domFrac(ii,dd);
                if phi <= 0, continue; end
                if dd <= 5
                    MsV = MsV + phi*P(ii).Ms_kAm*1000;
                    block = S.stableFrac(ii,dd);
                    r = min(0.95, P(ii).MrsMsDom(dd)*block*(1 + 0.20*S.shapeAnis(ii)));
                    Bh = max(1,S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                    MrsLoopV = MrsLoopV + phi*P(ii).Ms_kAm*1000*r*clgCDF(Bloop_mT,Bh,S.DPDom(ii,dd));
                    SIRMV = SIRMV + phi*P(ii).Ms_kAm*1000*r*clgCDF(Bsirm_mT,Bh,S.DPDom(ii,dd));
                elseif dd == 6
                    kHF = kHF + phi*max(P(ii).chiAmp,0);
                else
                    kHF = kHF - phi*abs(P(ii).chiAmp);
                end
            end
        end
        fLF = IR.MS2.MS2B_LF_Hz; fHF = IR.MS2.MS2B_HF_Hz;
        [cf,Cf] = modelFrequencyChi(S,[fLF; fHF]);
        A.kappaLF_SI = cf(1)*Cf.kappaScale;
        A.kappaHF_SI = cf(2)*Cf.kappaScale;
        A.chiLF_m3kg = A.kappaLF_SI/A.rho_kgm3;
        A.chiHF_m3kg = A.kappaHF_SI/A.rho_kgm3;
        A.Ms_Am = MsV;            A.Ms_Am2kg = MsV/A.rho_kgm3;
        A.MrsLoop_Am = MrsLoopV;  A.MrsLoop_Am2kg = MrsLoopV/A.rho_kgm3;
        A.SIRM_Am = SIRMV;        A.SIRM_Am2kg = SIRMV/A.rho_kgm3;
        A.kappaParaDia_SI = kHF;  A.chiParaDia_m3kg = kHF/A.rho_kgm3;
        A.Bloop_mT = Bloop_mT;    A.Bsirm_mT = Bsirm_mT;
        A.perWhat = 'per kg of sample'; A.perShort = '';
        if isfield(S,'isMagneticBasis') && S.isMagneticBasis
            if S.magConcKnown
                A.basisNote = sprintf('Magnetic fraction %% basis; magnetic minerals %.3g mass %% of sample; rho_mix = %.3f g/cm3', ...
                    S.magConcPct,A.rho_kgm3/1000);
            else
                A.perWhat = 'per kg of magnetic minerals (concentration unknown)';
                A.perShort = ' of magnetic minerals';
                A.basisNote = sprintf('Magnetic fraction %% basis; concentration unknown: per kg of magnetic minerals; rho = %.3f g/cm3', ...
                    A.rho_kgm3/1000);
            end
        else
            A.basisNote = sprintf('%s basis; rows = whole specimen; rho_mix = %.3f g/cm3', ...
                S.abundanceBasis,A.rho_kgm3/1000);
        end
    end

    function T = absolutePropertiesTable(S)
        A = absoluteMixtureProperties(S);
        q = {'Mixture density','g/cm3',A.rho_kgm3/1000; ...
             'kappa LF (MS2 465 Hz)','SI',A.kappaLF_SI; ...
             'chi LF (MS2 465 Hz)','m3/kg',A.chiLF_m3kg; ...
             'chi HF (MS2 4650 Hz)','m3/kg',A.chiHF_m3kg; ...
             'chi para+dia (high-field slope)','m3/kg',A.chiParaDia_m3kg; ...
             'Ms','Am2/kg',A.Ms_Am2kg; ...
             sprintf('Mrs after %.0f mT (VFTB loop)',A.Bloop_mT),'Am2/kg',A.MrsLoop_Am2kg; ...
             sprintf('SIRM at %.0f mT (IM-10-30)',A.Bsirm_mT),'Am2/kg',A.SIRM_Am2kg};
        T = table(string(q(:,1)),string(q(:,2)),cell2mat(q(:,3)),'VariableNames',{'Quantity','Unit','Value'});
        T.Note = repmat(string(A.basisNote),height(T),1);
    end

    function [BhalfDom,DPDom,dEffNm] = componentCoercivity(S)
        % Median remanence coercivity (mT, before the particle-
        % shape multiplier) and CLG dispersion for every (mineral, domain)
        % component, from the component's effective grain size.
        nMin = numel(P);
        BhalfDom = zeros(nMin,5); DPDom = zeros(nMin,5); dEffNm = NaN(nMin,5);
        for ii = 1:nMin
            if P(ii).Bhalf <= 0, continue; end
            for dd = 1:5
                if ~P(ii).allowedDomains(dd), continue; end
                [xNm,wx] = domainSizeDistribution(S,ii,dd);
                dEffNm(ii,dd) = exp(sum(wx.*log(xNm)));
                BhalfDom(ii,dd) = max(1, P(ii).Bhalf*P(ii).BhalfDomMult(dd)* ...
                    coercivityFromSize(dEffNm(ii,dd),P(ii).d_ref_nm,P(ii).Hc_size_exponent));
                DPDom(ii,dd) = max(0.08, P(ii).DPdom(dd));
            end
        end
    end

    function [xNm,wx] = domainSizeDistribution(S,ii,dd)
        % Grain-size distribution of the (mineral ii,
        % domain dd) population. The row's lognormal distribution (median =
        % Size nm, CV = Size spread) is multiplied by the same soft domain-
        % membership curve used to estimate domain probabilities
        % (domainMembershipCurves), so e.g. the SD column of a magnetite row
        % only contains the sizes of that row that fall in the SD window.
        % Returns sizes xNm and normalized weights wx (sum = 1).
        medianNm = max(double(S.sizeNm(ii)),1);
        xNm = logspace(log10(max(0.5,medianNm/100)),log10(max(1e5,medianNm*100)),600)';
        dx  = gradient(xNm);
        pdf = lognormalPDFnm(xNm,medianNm,S.sizeSpreadPct(ii));
        C   = domainMembershipCurves(P(ii),xNm,S.boundarySpreadPct(ii),domainNames);
        wprod = pdf.*C(:,dd).*dx;
        wwin  = C(:,dd).*gradient(log(xNm));
        % Blend with the domain's own size window when the
        % fraction assigned to this domain in the table is larger than the
        % fraction the row's size distribution can supply. pSize = share of
        % the row's grains that fall in this domain's window; the assigned
        % fraction it explains, p = pSize/assigned, keeps the row's sizes;
        % the rest takes sizes typical of the domain (log-uniform over its
        % window). Example: an 80 nm magnetite row with 10 % MD gives MD
        % grains of ~10 um, not ~0.13 um at the edge of the MD window.
        pSize = sum(wprod)/max(sum(pdf.*dx),eps);
        assigned = 0;
        if isfield(S,'domFrac'), assigned = S.domFrac(ii,dd); end
        if assigned > 0
            p = min(1, pSize/assigned);
        else
            p = double(pSize > 1e-9);
        end
        wraw = zeros(size(xNm));
        if sum(wprod) > 0, wraw = wraw + p*wprod/sum(wprod); end
        if sum(wwin)  > 0, wraw = wraw + (1-p)*wwin/sum(wwin); end
        if sum(wraw) <= 0
            wraw = zeros(size(xNm));
            [~,kk] = min(abs(xNm - medianNm)); wraw(kk) = 1;
        end
        wx = wraw./sum(wraw);
    end

    function F = stableRemanenceFraction(S)
        % Fraction of every (mineral, domain) population that
        % is blocked at S.tempC_ref over S.Tobs_s_ref, averaged over that
        % population's grain-size distribution. Identical to s0 of the
        % thermal kernel, so hysteresis, IRM, ARM, AF, thermal and Lowrie
        % tabs count the same grains as remanence carriers.
        nRow = numel(P);
        F = zeros(nRow,5);
        for irow = 1:nRow
            for idom = 1:5
                if S.domFrac(irow,idom) <= 0 || ~P(irow).allowedDomains(idom), continue; end
                [~,~,~,sRoom0] = thermalSurvivalComponent(S,irow,idom,S.tempC_ref,S.Tobs_s_ref);
                F(irow,idom) = min(max(sRoom0,0),1);
            end
        end
    end

    function [survive,TbGrid,wGrid,s0,sRoomGrain] = thermalSurvivalComponent(S,ii,dd,T,Tobs_s)
        % Shared thermal-unblocking kernel used by Tab 8
        % (modelThermalDemag) and Tab 11 (modelLowrie3Axis).
        % survive(T) = fraction of the (ii,dd) population that carries
        % remanence at room temperature AND is still blocked after a step to
        % temperature T held for Tobs_s seconds. s0 = fraction carrying
        % remanence at room temperature (the NRM / room-T IRM itself).
        %  - SP, SD, PSD and Hard (dd = 1,2,3,5): Neel-Brown blocking with a
        %    temperature-dependent anisotropy K(T) = K20*[Ms(T)/Ms(20C)]^n
        %    (blockingTemperatureKT), evaluated for every size of the
        %    population's grain-size distribution (domainSizeDistribution).
        %    Each grain's survival is a 5 C logistic around its Tb (small
        %    compositional spread; avoids stair-steps on coarse grids).
        %  - MD (dd = 4): single-domain Neel theory does not apply (Kent &
        %    Miller 1987); a logistic centered on Tub is used.
        %  - Room-temperature remanence uses the measurement time
        %    S.Tobs_s_ref (JR-6 reference) at S.tempC_ref, so M0 does
        %    not depend on the oven hold time. Steps at or below S.tempC_ref
        %    are treated as unheated (survive = s0), so an initial 20 C step
        %    is exactly the NRM.
        T = T(:);
        Pi = P(ii);
        Troom = S.tempC_ref;
        if dd == 4
            width = max(12,Pi.Twidth);
            TbGrid = Pi.Tub; wGrid = 1;
            sRoomGrain = 1./(1 + exp((Troom - Pi.Tub)./width));
            sStep = 1./(1 + exp((T - Pi.Tub)./width));
            survive = min(sStep, sRoomGrain);
            s0 = sRoomGrain;
        else
            [xNm,wGrid] = domainSizeDistribution(S,ii,dd);
            nK = 2;
            if isfield(Pi,'Kexp_n') && isfinite(Pi.Kexp_n) && Pi.Kexp_n > 0, nK = Pi.Kexp_n; end
            beta = 0.43;
            if isfield(Pi,'beta_bloch') && isfinite(Pi.beta_bloch) && Pi.beta_bloch > 0, beta = Pi.beta_bloch; end
            TbGrid = blockingTemperatureKT(xNm,Pi.Keff_kJm3,Pi.tau0_s,Tobs_s,Pi.Tub,beta,nK,Troom);
            TbRoom = blockingTemperatureKT(xNm,Pi.Keff_kJm3,Pi.tau0_s,S.Tobs_s_ref,Pi.Tub,beta,nK,Troom);
            sRoomGrain = 1./(1 + exp(min(max((Troom - TbRoom.')./5,-700),700)));   % [1 x nSizes]
            z = min(max((T - TbGrid.')./5,-700),700);                              % [nT x nSizes]
            sStep = min(1./(1 + exp(z)), sRoomGrain);       % implicit expansion over rows
            survive = sStep*wGrid;
            s0 = sRoomGrain*wGrid;
        end
        unheated = T <= Troom;
        survive(unheated) = s0;
        if S.goethiteAlteration && contains(Pi.name,'Goethite')
            survive = survive.*(1 - 0.35./(1 + exp(-(T - 315)./18)));
        end
    end

    function [Mrem,spec,T50,comp,MremGeol,T50geol] = modelThermalDemag(S,T)
        %  (1) Blocking temperatures from Neel-Brown with temperature-
        %      dependent anisotropy K(T) (Pullaiah et al. 1975), no hard cap.
        %  (2) Each mineral/domain population is spread over its lognormal
        %      grain-size distribution instead of a single median size.
        %  (3) M/M0 is normalized by the modeled NRM at the reference room
        %      temperature S.tempC_ref (20 C) and JR-6 measurement time
        %      S.Tobs_s_ref, so the first point is exactly 1 when the first
        %      step is 20 C (unheated) and M0 does not depend on hold time.
        % The kernel removes grains that are unblocked at room temperature.
        % Outputs: comp = per-mineral struct (name, NRM share, Tb50 at lab
        % hold time and at 1e5 yr); MremGeol/T50geol = the same curve for a
        % 1e5-yr hold (natural-equivalent), normalized by the same lab NRM.
        T = T(:);
        M = zeros(size(T)); Mg = zeros(size(T)); M0 = 0;
        nMin = numel(P);
        nrm = zeros(nMin,1);
        TbLab = cell(nMin,1); TbGeo = cell(nMin,1); Wt = cell(nMin,1);
        for ii = 1:nMin
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                amp = w*P(ii).Mamp*P(ii).MrsMsDom(dd);
                if amp <= 0, continue; end
                [sL,tbL,wL,s0,sRoom] = thermalSurvivalComponent(S,ii,dd,T,S.Tobs_thermal_s);
                [sG,tbG]             = thermalSurvivalComponent(S,ii,dd,T,S.Tobs_geol_s);
                M0 = M0 + amp*s0;
                M  = M  + amp*sL;
                Mg = Mg + amp*sG;
                nrm(ii) = nrm(ii) + amp*s0;
                carry = amp*wL(:).*sRoom(:);                 % grains carrying NRM at room T
                TbLab{ii} = [TbLab{ii}; tbL(:)];
                TbGeo{ii} = [TbGeo{ii}; tbG(:)];
                Wt{ii}    = [Wt{ii}; carry];
            end
        end
        comp = struct('name',{},'nrmShare',{},'Tb50_lab_C',{},'Tb50_geol_C',{});
        if M0 <= eps
            Mrem = zeros(size(T)); spec = Mrem; T50 = NaN;
            MremGeol = Mrem; T50geol = NaN; return;
        end
        for ii = 1:nMin
            if nrm(ii) <= 1e-6*M0, continue; end
            comp(end+1) = struct('name',P(ii).name,'nrmShare',nrm(ii)/M0, ...
                'Tb50_lab_C',weightedMedianTb(TbLab{ii},Wt{ii}), ...
                'Tb50_geol_C',weightedMedianTb(TbGeo{ii},Wt{ii})); %#ok<AGROW>
        end
        Mrem = M./M0;
        MremGeol = Mg./M0;
        spec = -gradient(Mrem,T);
        spec(spec < 0) = 0;
        spec = spec./max(abs(spec)+eps);
        T50 = crossingX(T,Mrem,0.5);
        T50geol = crossingX(T,MremGeol,0.5);
    end

    function [Tfull,chiHeat,chiCool,deriv,parts] = modelFullChiT(S,Tlow,Thigh)
        Tlow = Tlow(:); Thigh = Thigh(:);
        [chiLow,lowParts] = modelLowTChi(S,Tlow);
        [heatHigh,coolHigh,highParts] = modelHighTChi(S,Thigh);
        lowScale = interp1(Tlow,chiLow,20,'linear','extrap');
        highScale = interp1(Thigh,heatHigh,20,'linear','extrap');
        if highScale <= 0, highScale = 1; end
        heatHigh = heatHigh*(lowScale/highScale);
        coolHigh = coolHigh*(lowScale/highScale);
        Tfull = [Tlow; Thigh(Thigh > 25)];
        chiHeat = [chiLow; heatHigh(Thigh > 25)];
        chiCool = [chiLow; coolHigh(Thigh > 25)];
        deriv = -gradient(chiHeat,Tfull);
        deriv = deriv./max(abs(deriv)+eps);
        parts.magnetite = [lowParts.magnetite; highParts.magnetite(Thigh > 25)];
        parts.hard = [lowParts.hard; highParts.hard(Thigh > 25)];
        parts.paraDia = [lowParts.paraDia; highParts.paraDia(Thigh > 25)];
    end

    function [chiLow,parts] = modelLowTChi(S,Tc)
        TK = Tc + 273.15;
        chi = zeros(size(Tc));
        magPart = zeros(size(Tc)); hardPart = zeros(size(Tc)); pdPart = zeros(size(Tc));
        for ii = 1:numel(P)
            for dd = 1:7
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                if w <= 0, continue; end
                if dd <= 5
                    amp = w*kappaOf(P(ii),dd);
                    base = amp.*(1 + 0.10*(25-Tc)/221);
                    verwey = 1 + P(ii).VerweyAmp*tanh((TK-120)./5);
                    morin = 1 - P(ii).MorinAmp./(1 + exp((TK-263)./6));
                    contrib = base.*verwey.*morin;
                    chi = chi + contrib;
                    if ii <= 3
                        magPart = magPart + contrib;
                    else
                        hardPart = hardPart + contrib;
                    end
                elseif dd == 6
                    contrib = w*max(P(ii).chiAmp,0).*(293.15./max(TK,1));
                    chi = chi + contrib; pdPart = pdPart + contrib;
                elseif dd == 7
                    contrib = -w*abs(P(ii).chiAmp).*ones(size(Tc));
                    chi = chi + contrib; pdPart = pdPart + contrib;
                end
            end
        end
        chiLow = normalizeToMax(chi);
        parts.magnetite = normalizeToMax(magPart);
        parts.hard = normalizeToMax(hardPart);
        parts.paraDia = pdPart./max(abs(chi)+eps);
    end

    function [heat,cool,parts] = modelHighTChi(S,T)
        T = T(:);
        heat = zeros(size(T)); cool = zeros(size(T));
        magPart = zeros(size(T)); hardPart = zeros(size(T)); pdPart = zeros(size(T));
        for ii = 1:numel(P)
            for dd = 1:7
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                if w <= 0, continue; end
                if dd <= 5
                    amp = w*kappaOf(P(ii),dd);
                    tc = max(P(ii).Tc,1);
                    base = 1./(1 + exp((T - tc)./max(P(ii).Twidth,5)));
                    hop = 1 + 0.20*exp(-0.5*((T-(tc-25))./max(18,P(ii).Twidth)).^2);
                    alterationLoss = 1 - P(ii).AlterAmp./(1 + exp(-(T - max(P(ii).AlterT,tc))./25));
                    if S.goethiteAlteration && contains(P(ii).name,'Goethite')
                        alterationLoss = alterationLoss.*(1 + 0.45*exp(-0.5*((T-315)./30).^2));
                    end
                    h = amp.*base.*hop.*alterationLoss;
                    c = amp.*base.*(1 + P(ii).CoolGain);
                    heat = heat + h; cool = cool + c;
                    if ii <= 3
                        magPart = magPart + h;
                    else
                        hardPart = hardPart + h;
                    end
                elseif dd == 6
                    Tk = T + 273.15;
                    contrib = w*max(P(ii).chiAmp,0).*(293.15./Tk);
                    heat = heat + contrib; cool = cool + contrib; pdPart = pdPart + contrib;
                elseif dd == 7
                    contrib = -w*abs(P(ii).chiAmp).*ones(size(T));
                    heat = heat + contrib; cool = cool + contrib; pdPart = pdPart + contrib;
                end
            end
        end
        scale = max(abs(heat));
        if scale <= 0, scale = 1; end
        heat = heat./scale; cool = cool./scale;
        parts.magnetite = magPart./scale;
        parts.hard = hardPart./scale;
        parts.paraDia = pdPart./scale;
    end

    function [Tmt,Mht,Mlt,deriv] = modelMT(S,Thigh,Tlow)
        Thigh = Thigh(:); Tlow = Tlow(:);
        highRaw = zeros(size(Thigh));
        lowRaw = zeros(size(Tlow));
        total = 0;
        B_T = S.mtField_mT*1e-3;
        for ii = 1:numel(P)
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                amp = w*P(ii).Mamp*D.Mamp(dd);
                if amp <= 0, continue; end
                below = Thigh < P(ii).Tc;
                msT = zeros(size(Thigh));
                % Per-mineral Bloch-Weiss exponent.
                if isfield(P(ii),'beta_bloch') && isfinite(P(ii).beta_bloch) && P(ii).beta_bloch > 0
                    beta_i = P(ii).beta_bloch;
                else
                    beta_i = 0.43;   % default
                end
                msT(below) = (1 - Thigh(below)./max(P(ii).Tc,1)).^beta_i;
                B0 = max(S.BhalfDom(ii,dd),5)*1e-3;
                resp = min(1,B_T/(3*B0));
                highRaw = highRaw + amp*msT*resp;
                TK = Tlow + 273.15;
                verweyDrop = verweyInFieldDrop(B_T,P(ii).VerweyAmp);
                lowFeature = (1 - 0.5*verweyDrop*(1 - tanh((TK-120)./5))) .* ...
                    (1 - 0.5*P(ii).MorinAmp./(1+exp((TK-263)./6)));
                lowRaw = lowRaw + amp*lowFeature.*lowTemperatureMsGain(Tlow,P(ii).Tc,beta_i)*resp;
                total = total + amp;
            end
        end
        high = highRaw./max(total,eps);
        low = lowRaw./max(total,eps);
        lowScale = interp1(Tlow,low,20,'linear','extrap');
        highScale = interp1(Thigh,high,20,'linear','extrap');
        if lowScale > 0
            low = low*(highScale/lowScale);
        end
        Tmt = [Tlow; Thigh(Thigh > max(Tlow))];
        combined = [low; high(Thigh > max(Tlow))];
        scaleMT = max(combined+eps);
        Mht = combined./scaleMT;
        Mlt = [low; nan(size(high(Thigh > max(Tlow))))]./scaleMT;
        deriv = -gradient(Mht,Tmt);
        deriv = deriv./max(abs(deriv)+eps);
    end

    function [soft,medium,hard,total,axisFractions,axisWindowFractions] = modelLowrie3Axis(S,T)
        % Thermal unblocking uses the same kernel as Tab 8
        % (thermalSurvivalComponent: K(T) Neel-Brown blocking over each
        % population's grain-size distribution, TD-48 hold time from the
        % Tab 8 "Plateau hold (min)" field). Curves are normalized by the
        % modeled three-axis IRM at the reference room temperature
        % S.tempC_ref, so total(20 C) = 1.
        % The IRM is imparted at room temperature, so grains unblocked at
        % 20 C carry none of it.
        T = T(:);
        softRaw = zeros(size(T)); medRaw = zeros(size(T)); hardRaw = zeros(size(T));
        a0 = [0 0 0]; aWin = [0 0 0];
        Bsoft = 100;
        Bmed = 400;
        Bhard = fig.UserData.instrumentRegistry.IM1030.pulse_mT_max;
        for ii = 1:numel(P)
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                amp = w*P(ii).Mamp*P(ii).MrsMsDom(dd);
                if amp <= 0, continue; end
                % Size-modulated coercivity multiplier.
                Bhalf = max(1,S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                DP = S.DPDom(ii,dd);
                % Vector (orthogonal-axis) Lowrie fractions;
                % scalar windows kept for comparison
                wSoft = clgWindowFraction(0,Bsoft,Bhalf,DP);
                wMed  = clgWindowFraction(Bsoft,Bmed,Bhalf,DP);
                wHard = clgWindowFraction(Bmed,Bhard,Bhalf,DP);
                [fSoft,fMed,fHard] = lowrieVectorFractions(Bhalf,DP,Bsoft,Bmed,Bhard);
                [sv,~,~,s0] = thermalSurvivalComponent(S,ii,dd,T,S.Tobs_thermal_s);
                aWin = aWin + amp*s0*[wSoft wMed wHard];
                softRaw = softRaw + amp*fSoft*sv; a0(1) = a0(1)+amp*fSoft*s0;
                medRaw  = medRaw  + amp*fMed*sv;  a0(2) = a0(2)+amp*fMed*s0;
                hardRaw = hardRaw + amp*fHard*sv; a0(3) = a0(3)+amp*fHard*s0;
            end
        end
        denom = max(sum(a0),eps);
        soft = softRaw./denom;
        medium = medRaw./denom;
        hard = hardRaw./denom;
        total = soft + medium + hard;
        axisFractions = a0./denom;
        axisWindowFractions = aWin./max(sum(aWin),eps);
    end

    function [Bc,Bu,Z] = modelFORCConcept(S)
        Bc = linspace(1,1000,180);
        Bu = linspace(-150,150,140);
        [XX,YY] = meshgrid(Bc,Bu);
        Z = zeros(size(XX));
        for ii = 1:numel(P)
            for dd = 1:5
                w = S.minFrac(ii)*S.domFrac(ii,dd);
                block = S.stableFrac(ii,dd);
                amp = w*P(ii).Mamp*P(ii).MrsMsDom(dd)*block;
                if amp <= 0, continue; end
                % Size-modulated coercivity multiplier.
                centerBc = max(2,S.BhalfDom(ii,dd)*S.shapeHcMult(ii));
                sigBc = max(8,centerBc*(0.25 + 0.7*S.DPDom(ii,dd)));
                centerBu = [0 0 10 -25 5];
                sigBu = [18 25 45 60 55];
                Z = Z + amp*exp(-0.5*((XX-centerBc)./sigBc).^2 -0.5*((YY-centerBu(dd))./sigBu(dd)).^2);
            end
        end
        Z = Z./max(Z(:)+eps);
    end
end

%% Local helper functions
function Hloop = makeLoopAxis(Hmax,nHalf)
H_up = linspace(-Hmax,Hmax,nHalf);
H_down = linspace(Hmax,-Hmax,nHalf);
Hloop = [H_up H_down H_up]';
end

function txt = stepListString(v)
v = v(:)';
pieces = arrayfun(@(x)sprintf('%g',x),v,'UniformOutput',false);
txt = strjoin(pieces,', ');
end

function v = parseStepVector(txt,defaultV,minVal,maxVal,forceZero)
raw = char(string(txt));
numPattern = '[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?';
colonPattern = ['(' numPattern ')\s*:\s*(' numPattern ')\s*:\s*(' numPattern ')'];
colonTokens = regexp(raw,colonPattern,'tokens');
expanded = [];
for kk = 1:numel(colonTokens)
    vals = str2double(colonTokens{kk});
    if numel(vals) == 3 && all(isfinite(vals)) && vals(2) ~= 0
        a = vals(1); step = vals(2); b = vals(3);
        if sign(step) == sign(b-a) || abs(b-a) < eps
            seq = a:step:b;
            if numel(seq) <= 2000
                expanded = [expanded; seq(:)]; %#ok<AGROW>
            end
        end
    end
end
rawNoColon = regexprep(raw,colonPattern,' ');
tokens = regexp(rawNoColon,numPattern,'match');
if isempty(tokens) && isempty(expanded)
    v = defaultV(:);
else
    v = [expanded; str2double(tokens(:))];
    v = v(isfinite(v));
end
v = abs(v(:));
v = v(v >= minVal & v <= maxVal);
if forceZero && ~any(v == 0)
    v = [0; v];
end
if numel(v) < 2
    v = defaultV(:);
    v = abs(v);
end
v = unique(v,'sorted');
end


function [xFine,yFine,specFine,peakX,peakY,interval,allIntervals,rawPeakMax] = smoothDerivativeSpectrum(x,y,xMode,signMode,halfWidth,sigmaPts,externalScale)
% Smoothed derivative spectrum using modified Akima interpolation + adaptive Gaussian smoothing.
% Resample at ~100x original treatment-step density, use spline
% interpolation, then apply edge-aware Gaussian smoothing. The nominal kernel is
% 31 points (15 backward + point + 15 forward), but it is truncated and
% re-normalized near interval borders and adapted to local experimental step spacing.
% This is a visualization and peak-detection aid; it does not add information
% beyond the original treatment steps.
% halfWidth and sigmaPts are optional arguments read from
% the mixture state; defaults (15, 5) apply when the
% caller omits them.
if nargin < 5 || isempty(halfWidth) || ~isfinite(halfWidth) || halfWidth < 1
    halfWidth = 15;
end
if nargin < 6 || isempty(sigmaPts) || ~isfinite(sigmaPts) || sigmaPts < 1
    sigmaPts = max(1, round(halfWidth/3));
end
% Optional external normalization scale. When provided,
% specFine is divided by externalScale instead of its own max, so the
% caller can plot several curves on the same amplitude scale (e.g.
% mineral-group derivatives sharing the bulk-heat scale). rawPeakMax is
% always returned so the caller can chain: pass it as externalScale to
% subsequent calls.
if nargin < 7 || isempty(externalScale) || ~isfinite(externalScale) || externalScale <= 0
    externalScale = [];
end
rawPeakMax = 0;
x = x(:); y = y(:);
valid = isfinite(x) & isfinite(y);
x = x(valid); y = y(valid);
[x,order] = sort(x); y = y(order);
[x,uniqueIdx] = unique(x,'stable'); y = y(uniqueIdx);
interval = derivativeIntervalStruct();
allIntervals = repmat(derivativeIntervalStruct(),0,1);
if numel(x) < 2
    xFine = x; yFine = y; specFine = zeros(size(y)); peakX = zeros(0,1); peakY = zeros(0,1); return;
end
if nargin < 3 || isempty(xMode), xMode = 'linear'; end
if nargin < 4 || isempty(signMode), signMode = 'negative'; end
switch lower(xMode)
    case 'log10'
        u = log10(max(x,realmin));
    otherwise
        u = x;
end
[u,uidx] = unique(u,'stable'); x = x(uidx); y = y(uidx);
if numel(u) < 2
    xFine = x; yFine = y; specFine = zeros(size(y)); peakX = zeros(0,1); peakY = zeros(0,1); return;
end
% Resampling rule: about 10x more intervals than the original
% experiment steps. Using nAug intervals creates nAug+1 points.
nAug = max(200, 100*numel(u));
uFine = linspace(min(u),max(u),nAug+1)';
yInterp = interp1(u,y,uFine,'spline','extrap');
yInterp = min(max(yInterp,min(y)-0.05*rangeSafe(y)),max(y)+0.05*rangeSafe(y));
% Adaptive/edge-aware Gaussian smoothing. Average-spacing intervals use 15 points
% forward/backward; shorter local intervals use fewer points, longer intervals can
% use more, and borders are truncated instead of padded.
localHalfWidth = adaptiveGaussianHalfWidths(uFine,u,halfWidth);
yFine = gaussianSmoothVector(yInterp,halfWidth,sigmaPts,localHalfWidth);
% Preserve monotonic character for experiments expected to be monotonic.
if any(strcmpi(signMode,{'positive','acquisition','gap'}))
    yFine = cummax(yFine);
else
    yFine = flipud(cummax(flipud(yFine)));
end
dydu = gradient(yFine,uFine);
if any(strcmpi(signMode,{'positive','acquisition','gap'}))
    specFine = dydu;
else
    specFine = -dydu;
end
specFine(specFine < 0) = 0;
specFine = gaussianSmoothVector(specFine,halfWidth,sigmaPts,localHalfWidth);
% Capture pre-normalization amplitude, then normalize.
rawPeakMax = max(abs(specFine));
if ~isempty(externalScale)
    if externalScale > 0
        specFine = specFine / externalScale;
    end
elseif rawPeakMax > 0
    specFine = specFine / rawPeakMax;
end
if strcmpi(xMode,'log10')
    xFine = 10.^uFine;
else
    xFine = uFine;
end
% Peak filtering is intentionally conservative after smoothing.
if strcmpi(xMode,'log10')
    minPeakSeparationX = max(0.02*(max(xFine)-min(xFine)), median(abs(diff(xFine)))*10);
else
    minPeakSeparationX = max(0.04*(max(xFine)-min(xFine)), median(abs(diff(xFine)))*12);
end
peakIdx = spectrumPeakIndices(xFine,specFine,minPeakSeparationX,0.12,8);
peakX = xFine(peakIdx); peakY = specFine(peakIdx);
allIntervals = derivativeIntervalsForPeaks(xFine,uFine,specFine,peakIdx);
if ~isempty(allIntervals)
    interval = allIntervals(1);
end
end

function [xFine,dFine,posX,posY,negX,negY,posIntervals,negIntervals,rawPeakMax] = smoothSignedDerivative(x,y,xMode,signMode,halfWidth,sigmaPts,externalScale)
% Smoothed signed derivative using modified Akima interpolation + adaptive Gaussian smoothing.
% No monotonic constraint is applied here because chi(T) and M(T) may be non-monotonic.
% HalfWidth and sigmaPts optional; defaults (15, 5) apply when omitted.
if nargin < 5 || isempty(halfWidth) || ~isfinite(halfWidth) || halfWidth < 1
    halfWidth = 15;
end
if nargin < 6 || isempty(sigmaPts) || ~isfinite(sigmaPts) || sigmaPts < 1
    sigmaPts = max(1, round(halfWidth/3));
end
% Optional external scale + rawPeakMax return (see
% smoothDerivativeSpectrum for the rationale). Used by updateFullChiT so
% mineral-group derivatives share the bulk-heat normalization.
if nargin < 7 || isempty(externalScale) || ~isfinite(externalScale) || externalScale <= 0
    externalScale = [];
end
rawPeakMax = 0;
x = x(:); y = y(:);
valid = isfinite(x) & isfinite(y);
x = x(valid); y = y(valid);
[x,order] = sort(x); y = y(order);
[x,uidx] = unique(x,'stable'); y = y(uidx);
posIntervals = repmat(derivativeIntervalStruct(),0,1);
negIntervals = repmat(derivativeIntervalStruct(),0,1);
if numel(x) < 2
    xFine = x; dFine = zeros(size(x)); posX = zeros(0,1); posY = zeros(0,1); negX = zeros(0,1); negY = zeros(0,1); return;
end
if nargin < 3 || isempty(xMode), xMode = 'linear'; end
if nargin < 4 || isempty(signMode), signMode = 'negative'; end
switch lower(xMode)
    case 'log10'
        u = log10(max(x,realmin));
    otherwise
        u = x;
end
[u,uidx] = unique(u,'stable'); x = x(uidx); y = y(uidx);
% Resampling rule: about 10x more intervals than the original steps.
nAug = max(200, 100*numel(u));
uFine = linspace(min(u),max(u),nAug+1)';
yInterp = interp1(u,y,uFine,'spline','extrap');
localHalfWidth = adaptiveGaussianHalfWidths(uFine,u,halfWidth);
ySmooth = gaussianSmoothVector(yInterp,halfWidth,sigmaPts,localHalfWidth);
dFine = gradient(ySmooth,uFine);
if strcmpi(signMode,'negative')
    dFine = -dFine;
end
dFine = gaussianSmoothVector(dFine,halfWidth,sigmaPts,localHalfWidth);
% Capture pre-normalization amplitude, then normalize.
rawPeakMax = max(abs(dFine));
if ~isempty(externalScale)
    if externalScale > 0
        dFine = dFine / externalScale;
    end
elseif rawPeakMax > 0
    dFine = dFine / rawPeakMax;
end
if strcmpi(xMode,'log10')
    xFine = 10.^uFine;
else
    xFine = uFine;
end
minHeight = 0.05*max(abs(dFine));
minSep = max(0.005*(max(xFine)-min(xFine)),median(abs(diff(xFine))));
maxPeaks = 10;
posIdx = localPeakCandidates(dFine,minHeight);
negIdx = localPeakCandidates(-dFine,minHeight);
posIdx = selectSeparatedPeakIndices(xFine,dFine,posIdx,minSep,maxPeaks);
negIdx = selectSeparatedPeakIndices(xFine,-dFine,negIdx,minSep,maxPeaks);
posX = xFine(posIdx); posY = dFine(posIdx);
negX = xFine(negIdx); negY = dFine(negIdx);
posIntervals = derivativeIntervalsForPeaks(xFine,uFine,max(dFine,0),posIdx);
negIntervals = derivativeIntervalsForPeaks(xFine,uFine,max(-dFine,0),negIdx);
end

function localHalfWidth = adaptiveGaussianHalfWidths(uFine,uOrig,baseHalfWidth)
% Choose a smoothing half-width according to local original treatment-step spacing.
% Average original intervals use baseHalfWidth; short intervals use fewer points;
% long intervals can use more. This reduces excessive border/short-interval smoothing.
uFine = uFine(:); uOrig = uOrig(:);
if nargin < 3 || isempty(baseHalfWidth), baseHalfWidth = 15; end
localHalfWidth = baseHalfWidth*ones(size(uFine));
if numel(uOrig) < 2
    return;
end
du = abs(diff(uOrig));
du = du(isfinite(du) & du > 0);
if isempty(du)
    return;
end
medDu = median(du);
if ~isfinite(medDu) || medDu <= 0
    return;
end
origDiff = abs(diff(uOrig));
for ii = 1:numel(uFine)
    uf = uFine(ii);
    if uf <= uOrig(1)
        dloc = origDiff(1);
    elseif uf >= uOrig(end)
        dloc = origDiff(end);
    else
        idx = find(uf >= uOrig(1:end-1) & uf <= uOrig(2:end),1,'first');
        if isempty(idx), idx = max(1,min(numel(origDiff),round(numel(origDiff)/2))); end
        dloc = origDiff(idx);
    end
    hw = round(baseHalfWidth * dloc/medDu);
    localHalfWidth(ii) = max(3,min(30,hw));
end
end

function ySmooth = gaussianSmoothVector(y,halfWidth,sigmaPts,localHalfWidth)
% Lightweight Gaussian smoothing with edge-aware truncated/renormalized kernels.
% Unlike replicated padding, this avoids forcing artificial flat behavior near borders.
y = y(:);
if nargin < 2 || isempty(halfWidth), halfWidth = 15; end
if nargin < 3 || isempty(sigmaPts), sigmaPts = max(1,halfWidth/3); end
if nargin < 4 || isempty(localHalfWidth), localHalfWidth = halfWidth*ones(size(y)); end
if numel(y) < 3 || halfWidth <= 0
    ySmooth = y; return;
end
n = numel(y);
ySmooth = nan(size(y));
for ii = 1:n
    hw = round(localHalfWidth(min(ii,numel(localHalfWidth))));
    hw = max(1,min(hw,n-1));
    j1 = max(1,ii-hw);
    j2 = min(n,ii+hw);
    k = (j1:j2)' - ii;
    sigmaLocal = max(1,hw/3);
    if nargin >= 3 && ~isempty(sigmaPts)
        sigmaLocal = max(1,min(sigmaPts,sigmaLocal));
    end
    w = exp(-0.5*(k./sigmaLocal).^2);
    w = w./sum(w);
    ySmooth(ii) = sum(y(j1:j2).*w);
end
end

function interval = derivativeIntervalStruct()
interval.PeakX = NaN; interval.LeftX = NaN; interval.RightX = NaN; interval.PeakY = NaN;
end

function intervals = derivativeIntervalsForPeaks(xFine,uFine,specFine,peakIdx)
intervals = repmat(derivativeIntervalStruct(),0,1);
if isempty(peakIdx) || isempty(specFine) || max(specFine) <= 0 || numel(specFine) < 5
    return;
end
xFine = xFine(:); uFine = uFine(:); specFine = specFine(:);
d2 = gradient(gradient(specFine,uFine),uFine);
zc = find(d2(1:end-1).*d2(2:end) <= 0);
for jj = 1:numel(peakIdx)
    idx = peakIdx(jj);
    interval = derivativeIntervalStruct();
    interval.PeakX = xFine(idx);
    interval.PeakY = specFine(idx);
    leftCandidates = zc(zc < idx);
    rightCandidates = zc(zc >= idx);
    if ~isempty(leftCandidates)
        interval.LeftX = zeroCrossingX(xFine,uFine,d2,leftCandidates(end));
    else
        interval.LeftX = max(0,xFine(1));
    end
    if ~isempty(rightCandidates)
        interval.RightX = zeroCrossingX(xFine,uFine,d2,rightCandidates(1));
    else
        interval.RightX = xFine(end);
    end
    if ~isfinite(interval.LeftX) || ~isfinite(interval.RightX) || interval.LeftX >= interval.RightX
        interval = halfHeightFallbackInterval(interval,xFine,specFine,idx);
    end
    intervals(end+1,1) = interval; %#ok<AGROW>
end
end

function xz = zeroCrossingX(xFine,uFine,d2,idx)
idx = max(1,min(idx,numel(d2)-1));
u1 = uFine(idx); u2 = uFine(idx+1);
y1 = d2(idx); y2 = d2(idx+1);
if isfinite(y1) && isfinite(y2) && abs(y2-y1) > eps
    t = -y1/(y2-y1);
    t = max(0,min(1,t));
else
    t = 0.5;
end
uZ = u1 + t*(u2-u1);
% Use xFine interpolation so this works for both linear and log-transformed axes.
xz = interp1(uFine,xFine,uZ,'linear','extrap');
end

function interval = halfHeightFallbackInterval(interval,xFine,specFine,idx)
pk = max(specFine(idx),eps);
half = 0.5*pk;
l = find(specFine(1:idx) <= half,1,'last');
rRel = find(specFine(idx:end) <= half,1,'first');
if isempty(l), l = 1; end
if isempty(rRel), r = numel(xFine); else, r = idx + rRel - 1; end
interval.LeftX = max(0,xFine(l));
interval.RightX = xFine(r);
end



function xLevel = xAtCurveLevel(x,y,level)
% Return x where y crosses a target level for monotonic-like curves.
x = x(:); y = y(:);
ok = isfinite(x) & isfinite(y);
x = x(ok); y = y(ok);
xLevel = NaN;
if numel(x) < 2 || level < min(y) || level > max(y)
    return;
end
try
    % Sort by y to support decreasing demagnetization curves.
    [ys,idx] = sort(y);
    xs = x(idx);
    [ys,ia] = unique(ys,'stable');
    xs = xs(ia);
    if numel(ys) >= 2
        xLevel = interp1(ys,xs,level,'linear','extrap');
    end
catch
    xLevel = NaN;
end
end

function txt = thermalPeakPointText(peakT,peakM)
if isempty(peakT)
    txt = 'n/a';
    return;
end
n = min(numel(peakT),3);
parts = cell(1,n);
for ii = 1:n
    parts{ii} = sprintf('%.0f C at M/M0 %.2f',peakT(ii),peakM(ii));
end
txt = strjoin(parts,'; ');
if numel(peakT) > n
    txt = sprintf('%s; +%d more',txt,numel(peakT)-n);
end
end

function out = gapHalfSlopeMarkers(xSpec,spec,peakX,xCurve,yCurve)
% Mark the main GAP derivative peak and the two surrounding 50% derivative-height points.
out = struct('PeakX',NaN,'LeftX',NaN,'RightX',NaN,'PeakY',NaN, ...
    'LeftIRM',NaN,'PeakIRM',NaN,'RightIRM',NaN,'HalfHeight',NaN);
if nargin < 5 || isempty(xSpec) || isempty(spec) || isempty(peakX) || all(~isfinite(peakX))
    return;
end
xSpec = xSpec(:); spec = spec(:);
valid = isfinite(xSpec) & isfinite(spec) & xSpec > 0;
xSpec = xSpec(valid); spec = spec(valid);
if numel(xSpec) < 3 || max(spec) <= 0
    return;
end
[~,idx] = min(abs(log10(xSpec) - log10(max(peakX(1),realmin))));
idx = max(1,min(numel(xSpec),idx));
out.PeakX = xSpec(idx);
out.PeakY = spec(idx);
out.HalfHeight = 0.5*out.PeakY;
out.LeftX = halfHeightCrossing(xSpec,spec,idx,'left',out.HalfHeight);
out.RightX = halfHeightCrossing(xSpec,spec,idx,'right',out.HalfHeight);
out.PeakIRM = interpCurveAtX(xCurve,yCurve,out.PeakX,'log10');
out.LeftIRM = interpCurveAtX(xCurve,yCurve,out.LeftX,'log10');
out.RightIRM = interpCurveAtX(xCurve,yCurve,out.RightX,'log10');
end

function xh = halfHeightCrossing(x,spec,idx,side,target)
xh = NaN;
if strcmpi(side,'left')
    for ii = idx-1:-1:1
        if spec(ii) <= target && spec(ii+1) >= target
            xh = interpHalfX(x(ii),x(ii+1),spec(ii),spec(ii+1),target,'log10');
            return;
        end
    end
    xh = x(1);
else
    for ii = idx:numel(spec)-1
        if spec(ii) >= target && spec(ii+1) <= target
            xh = interpHalfX(x(ii),x(ii+1),spec(ii),spec(ii+1),target,'log10');
            return;
        end
    end
    xh = x(end);
end
end

function xh = interpHalfX(x1,x2,y1,y2,target,mode)
if nargin < 6, mode = 'linear'; end
if ~isfinite(y1) || ~isfinite(y2) || abs(y2-y1) < eps
    t = 0.5;
else
    t = (target-y1)/(y2-y1);
    t = max(0,min(1,t));
end
if strcmpi(mode,'log10') && x1 > 0 && x2 > 0
    u = log10(x1) + t*(log10(x2)-log10(x1));
    xh = 10.^u;
else
    xh = x1 + t*(x2-x1);
end
end

function yq = interpCurveAtX(x,y,xq,mode)
yq = NaN;
if ~isfinite(xq), return; end
x = x(:); y = y(:);
valid = isfinite(x) & isfinite(y);
if strcmpi(mode,'log10')
    valid = valid & x > 0 & xq > 0;
end
x = x(valid); y = y(valid);
if numel(x) < 2, return; end
[x,ord] = sort(x); y = y(ord);
if strcmpi(mode,'log10')
    yq = interp1(log10(x),y,log10(xq),'linear','extrap');
else
    yq = interp1(x,y,xq,'linear','extrap');
end
end

function T = gapHalfSlopeTable(g)
vars = {'Peak_B_mT','Left50_B_mT','Right50_B_mT','Peak_GAP_norm','HalfHeight_norm','IRM_at_peak','IRM_at_left50','IRM_at_right50'};
if ~isstruct(g) || ~isfinite(g.PeakX)
    T = table(NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,'VariableNames',vars);
else
    T = table(g.PeakX,g.LeftX,g.RightX,g.PeakY,g.HalfHeight,g.PeakIRM,g.LeftIRM,g.RightIRM,'VariableNames',vars);
end
end

function txt = gapHalfSlopeText(g)
if ~isstruct(g) || ~isfinite(g.LeftX) || ~isfinite(g.RightX)
    txt = 'n/a';
else
    txt = sprintf('%.1f-%.1f mT (peak %.1f mT)',g.LeftX,g.RightX,g.PeakX);
end
end

function T = intervalTable(interval,xName)
if nargin < 2 || isempty(xName), xName = 'X'; end
varNames = {['Peak_' xName],['Left_' xName],['Right_' xName],'Peak_norm'};
if isempty(interval)
    T = table([],[],[],[],'VariableNames',varNames);
    return;
end
peakX = [interval.PeakX]';
leftX = [interval.LeftX]';
rightX = [interval.RightX]';
peakY = [interval.PeakY]';
T = table(peakX,leftX,rightX,peakY,'VariableNames',varNames);
end

function txt = intervalText(interval,unitLabel)
if ~isstruct(interval) || ~isfinite(interval.LeftX) || ~isfinite(interval.RightX)
    txt = 'n/a';
else
    txt = sprintf('%.1f-%.1f %s',interval.LeftX,interval.RightX,unitLabel);
end
end

function pct = intervalRemovalPercent(interval,x,y)
% Percent of initial remanence removed across a derivative-defined interval.
% Assumes y is M/M0-like and x/y represent the smoothed monotonic curve.
pct = NaN;
if ~isstruct(interval) || isempty(interval) || ~isfinite(interval.LeftX) || ~isfinite(interval.RightX)
    return;
end
x = x(:); y = y(:);
valid = isfinite(x) & isfinite(y);
x = x(valid); y = y(valid);
if numel(x) < 2
    return;
end
[x,ord] = sort(x); y = y(ord);
leftX = max(min(x),min(interval.LeftX,interval.RightX));
rightX = min(max(x),max(interval.LeftX,interval.RightX));
if rightX <= leftX
    return;
end
yLeft = interp1(x,y,leftX,'linear','extrap');
yRight = interp1(x,y,rightX,'linear','extrap');
pct = 100*(yLeft - yRight);
if isfinite(pct)
    pct = max(0,min(100,pct));
end
end

function pct = intervalRemovalPctVector(intervals,x,y)
if isempty(intervals)
    pct = [];
    return;
end
pct = arrayfun(@(q)intervalRemovalPercent(q,x,y),intervals(:));
pct = pct(:);
end

function txt = percentText(pct)
if ~isfinite(pct)
    txt = 'n/a';
else
    txt = sprintf('%.1f%%',pct);
end
end

function r = rangeSafe(y)
y = y(isfinite(y));
if isempty(y)
    r = 1;
else
    r = max(y)-min(y);
    if r <= 0, r = max(abs(y)); end
    if r <= 0, r = 1; end
end
end


function selected = spectrumPeakIndices(x,y,minSep,minHeightFrac,maxPeaks)
x = x(:);
y = y(:);
selected = zeros(0,1);
if numel(y) < 3 || max(y) <= 0
    return;
end

idx = find(y(2:end-1) >= y(1:end-2) & y(2:end-1) > y(3:end)) + 1;
idx = idx(y(idx) >= minHeightFrac*max(y));
if isempty(idx)
    [~,idx] = max(y);
end

[~,order] = sort(y(idx),'descend');
idx = idx(order);
for kk = 1:numel(idx)
    cand = idx(kk);
    if isempty(selected) || all(abs(x(cand) - x(selected)) >= minSep)
        selected(end+1,1) = cand; %#ok<AGROW>
    end
    if isfinite(maxPeaks) && numel(selected) >= maxPeaks
        break;
    end
end
selected = sort(selected);
end

function [y,side,lim] = barLabelLayout(vals)
% Label positions and axis limits that keep the value of each bar inside the plot.
vals = vals(:)';
lo = min([0 vals]); hi = max([0 vals]);
span = hi - lo;
if ~isfinite(span) || span <= 0, span = 1; end
y = vals + 0.015*span; side = repmat({'bottom'},1,numel(vals));
neg = vals < -0.005*span;
y(neg) = vals(neg) - 0.015*span; side(neg) = {'top'};
lim = [lo-0.12*span*any(neg), hi+0.12*span];
end

function pos = initialWindowPosition(screenSize)
% Design size of the window, reduced when the screen is smaller.
w = min(1660,screenSize(3)-40); h = min(900,screenSize(4)-100);
pos = [max(5,min(25,screenSize(3)-w-15)) 50 w h];
end

function items = recordLayout(h,items)
% Save the design position of a container and everything inside it, parents first.
if nargin < 2
    items = struct('h',{},'pos',{},'kind',{},'parent',{});
end
items = recordLayoutItem(items,h,0);
end

function items = recordLayoutItem(items,h,parentIdx)
if ~isprop(h,'Position'), return; end
if isa(h,'matlab.ui.container.TabGroup')
    kind = 'tabs';
elseif isa(h,'matlab.ui.container.Panel')
    kind = 'panel';
elseif isa(h,'matlab.ui.control.UIAxes')
    kind = 'axes';
elseif isa(h,'matlab.ui.control.Slider')
    kind = 'slider';
else
    kind = 'control';
end
items(end+1) = struct('h',h,'pos',h.Position,'kind',kind,'parent',parentIdx);
me = numel(items);
if strcmp(kind,'tabs')
    pages = h.Children;
    for ii = 1:numel(pages)
        kids = allchild(pages(ii));
        for jj = 1:numel(kids), items = recordLayoutItem(items,kids(jj),me); end
    end
elseif strcmp(kind,'panel')
    kids = allchild(h);
    for jj = 1:numel(kids), items = recordLayoutItem(items,kids(jj),me); end
end
end

function applyLayout(items,windowSize)
% Scale all positions with the window. One rule for controls and plots keeps
% them apart at any size. Below 90 % of the design size the window scrolls.
P = scaledLayout({items.pos},{items.kind},[items.parent],windowSize);
for ii = 1:numel(items)
    if ~isvalid(items(ii).h), continue; end
    if strcmp(items(ii).kind,'axes')
        items(ii).h.OuterPosition = P(ii,:);
    else
        items(ii).h.Position = P(ii,:);
    end
end
end

function P = scaledLayout(pos,kind,parent,windowSize)
% New positions for a window size; designed for 1660 x 900 pixels.
tabHeader = 32;   % The strip with the tab names keeps its height
rootScale = max(windowSize(:)'./[1660 900],0.9);
n = numel(pos); P = zeros(n,4); inner = ones(n,2);
for ii = 1:n
    d = pos{ii};
    if parent(ii) == 0, s = rootScale; else, s = inner(parent(ii),:); end
    p = d.*[s s];
    if strcmp(kind{ii},'slider')
        p(4) = d(4); p(2) = s(2)*(d(2)+d(4)/2) - d(4)/2;
    elseif strcmp(kind{ii},'control') && d(4) <= 30   % Single-line controls do not grow in height
        p(4) = d(4)*min(s(2),1); p(2) = s(2)*(d(2)+d(4)/2) - p(4)/2;
    end
    P(ii,:) = p;
    if strcmp(kind{ii},'tabs')
        inner(ii,:) = [p(3)/d(3) (p(4)-tabHeader)/(d(4)-tabHeader)];
    else
        inner(ii,:) = p(3:4)./d(3:4);
    end
end
end

function addSpectrumPeakLabels(ax,peakX,peakY,unitLabel)
if isempty(peakX)
    return;
end
plot(ax,peakX,peakY,'v','MarkerSize',7,'LineWidth',1.2, ...
    'MarkerFaceColor',[0.85 0.1 0.08],'MarkerEdgeColor',[0.55 0 0]);
for kk = 1:numel(peakX)
    label = sprintf('%.1f %s, %.2f',peakX(kk),unitLabel,peakY(kk));
    text(ax,peakX(kk),min(1.05,peakY(kk)+0.045),label, ...
        'Color',[0.55 0 0],'FontSize',9,'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom');
end
end


function idx = localPeakCandidates(y,minHeight)
y = y(:);
idx = find(y(2:end-1) >= y(1:end-2) & y(2:end-1) > y(3:end) & y(2:end-1) >= minHeight) + 1;
if y(1) > y(2) && y(1) >= minHeight
    idx = [1; idx];
end
if y(end) > y(end-1) && y(end) >= minHeight
    idx = [idx; numel(y)];
end
end

function selected = selectSeparatedPeakIndices(x,score,idx,minSep,maxPeaks)
selected = zeros(0,1);
if isempty(idx)
    return;
end
[~,order] = sort(score(idx),'descend');
idx = idx(order);
for kk = 1:numel(idx)
    cand = idx(kk);
    if isempty(selected) || all(abs(x(cand) - x(selected)) >= minSep)
        selected(end+1,1) = cand; %#ok<AGROW>
    end
    if numel(selected) >= maxPeaks
        break;
    end
end
selected = sort(selected);
end

function addSignedPeakLabels(ax,posX,posY,negX,negY,unitLabel)
yl = ylim(ax);
offset = 0.04*max(diff(yl),eps);
if ~isempty(posX)
    plot(ax,posX,posY,'^','MarkerSize',7,'LineWidth',1.2, ...
        'MarkerFaceColor',[0.85 0.1 0.08],'MarkerEdgeColor',[0.55 0 0]);
    for kk = 1:numel(posX)
        label = sprintf('+ %.1f %s, %.2f',posX(kk),unitLabel,posY(kk));
        text(ax,posX(kk),posY(kk)+offset,label, ...
            'Color',[0.55 0 0],'FontSize',9,'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom');
    end
end
if ~isempty(negX)
    plot(ax,negX,negY,'v','MarkerSize',7,'LineWidth',1.2, ...
        'MarkerFaceColor',[0.10 0.30 0.85],'MarkerEdgeColor',[0 0.12 0.45]);
    for kk = 1:numel(negX)
        label = sprintf('- %.1f %s, %.2f',negX(kk),unitLabel,negY(kk));
        text(ax,negX(kk),negY(kk)-offset,label, ...
            'Color',[0 0.12 0.45],'FontSize',9,'HorizontalAlignment','center', ...
            'VerticalAlignment','top');
    end
end
end


function T = signedPeakTable(posX,posY,negX,negY,xName,yName)
peakType = [repmat({'positive'},numel(posX),1); repmat({'negative'},numel(negX),1)];
peakRank = [(1:numel(posX))'; (1:numel(negX))'];
xVal = [posX(:); negX(:)];
yVal = [posY(:); negY(:)];
T = table(peakType,peakRank,xVal,yVal,'VariableNames',{'Peak_type','Peak_rank',xName,yName});
end

function P = mineralProperties()
% Mineral parameter library.
% Numeric amplitudes remain semi-quantitative teaching defaults. Density,
% magnetic class and compatibility fields provide a source-of-truth layer for
% abundance conversion, validation, Help text and export metadata.
% Per-mineral Bloch-Weiss exponent beta_bloch used by
%   modelMT for the spontaneous-magnetization form Ms(T) = Ms0(1-T/Tc)^beta.
%   Defaults: 0.43 for ferrimagnets (magnetite family,
%   sulfides); 0.50 for hematite/goethite (mean-field default near Neel).
%   References: Bloch (1930); Dunlop &
%   Ozdemir (1997) ch. 3.
% Per-mineral size-scaling parameters d_ref_nm and
%   Hc_size_exponent that make coercivity depend on grain size across the
%   SD-PSD-MD-Hard range. Applied in modelHysteresis, modelIRM, modelAF,
%   modelARM, modelLowrie3Axis, modelFORCConcept and clgCoercivityComponentTable.
%   Defaults chosen from Dunlop & Ozdemir (1997) ch. 6 SD-PSD-MD Hc(d)
%   curves and Dunlop (2002) Day-plot mixing curves. Ferrimagnetic oxides:
%   d_ref ~ SD/PSD boundary (~60 nm magnetite), exponent 0.4 (moderate size
%   dependence). Hematite/goethite: d_ref ~ 500-1000 nm, exponent 0.25
%   (weaker size dependence, canted antiferromagnet). Sulfides use magnetite-
%   family defaults.
% Positional order of prop() args:
%   name, Mamp, chiAmp, Bhalf, DP, Tc, Twidth, Tub, VerweyAmp, MorinAmp,
%   AlterAmp, AlterT, CoolGain, density_gcm3, magClass, allowedDomains,
%   beta, d_ref_nm, Hc_size_exponent
P(1) = prop('Magnetite',        1.00, 1.00,  50, 0.22, 580, 30, 580, 0.20, 0.00, 0.00,   0, 0.00, 5.17, 'ferrimagnetic',                  [1 1 1 1 1 0 0], 0.43,   60, 0.40);
P(2) = prop('Titanomagnetite',  0.55, 0.70,  70, 0.25, 360, 45, 360, 0.02, 0.00, 0.00,   0, 0.00, 4.80, 'ferrimagnetic solid solution',   [1 1 1 1 1 0 0], 0.43,  100, 0.40);
P(3) = prop('Maghemite',        0.80, 0.90,  55, 0.22, 600, 50, 600, 0.00, 0.00, 0.35, 350, 0.25, 4.87, 'ferrimagnetic/metastable',       [1 1 1 1 1 0 0], 0.43,   40, 0.40);
P(4) = prop('Hematite',         0.05, 0.035,900, 0.35, 675, 35, 675, 0.00, 0.25, 0.00,   0, 0.00, 5.26, 'canted antiferromagnetic',       [1 0 0 0 1 1 0], 0.50,  500, 0.25);   % SP allowed
P(5) = prop('Goethite',         0.025,0.025,4500,0.45, 120, 35, 120, 0.00, 0.00, 0.45, 300, 0.15, 4.26, 'antiferromagnetic/hard',         [1 0 0 0 1 1 0], 0.50, 1000, 0.20);   % SP allowed; Tub = T_N = 120 C
P(6) = prop('Greigite',         0.18, 0.45,  85, 0.23, 330, 35, 330, 0.00, 0.00, 0.55, 330, 0.35, 4.05, 'ferrimagnetic sulfide',          [1 1 1 1 1 0 0], 0.43,  120, 0.40);
P(7) = prop('Pyrrhotite',       0.20, 0.35,  95, 0.25, 325, 35, 325, 0.00, 0.00, 0.35, 325, 0.25, 4.60, 'ferri/antiferromagnetic sulfide',[0 1 1 1 1 0 0], 0.43,  200, 0.35);
P(8) = prop('Paramag silicate', 0.00, 0.010,  0, 0.30,   0,  1,   0, 0.00, 0.00, 0.00,   0, 0.00, 2.85, 'paramagnetic',                   [0 0 0 0 0 1 0], 0.50, 1000, 0.00);
P(9) = prop('Quartz/calcite',   0.00,-0.004,  0, 0.30,   0,  1,   0, 0.00, 0.00, 0.00,   0, 0.00, 2.65, 'diamagnetic',                    [0 0 0 0 0 0 1], 0.50, 1000, 0.00);
P = addRelaxationDefaults(P);
P = addCalibratedProperties(P);   % Overrides Mamp, chiAmp, Bhalf, DP, size law
[P.tmX] = deal(NaN);
[P.thrNm] = deal([]);
P = applyTitanoComposition(P,0.35);
end

function P = applyTitanoComposition(P,x)
% Composition-dependent properties of titanomagnetite
% Fe(3-x)Ti(x)O4, 0 <= x <= 0.6.
%   Tc = 578 - 580 x - 150 x^2 (deg C): Bleil & Petersen (1982), Lattard et
%     al. (2006), as quoted by Jackson & Bowles (2018). Reproduces the x-Tc
%     pairs tabulated there within ~10 C (Lascar x 0.31, 382 C).
%   Ms(20 C) = 480 (1-x) [(1-T/Tc)/(1-T/Tc0)]^0.43 (kA/m; kelvin): linear
%     loss of moment with Ti at 0 K, then thermal reduction by the lower Tc.
%     TM60: 146 kA/m (29.5 Am2/kg). Published: 125 kA/m (Dunlop & Ozdemir
%     1997), 141 kA/m (Cych et al. 2024), 27.5 Am2/kg.
%   density: linear, 5.17 (magnetite) to 4.78 g/cm3 (ulvospinel).
%   chi, Bhalf, d_ref, Keff, domain limits: linear between the magnetite
%     value and the titanomagnetite value of the library table, taken as
%     TM60 (assumption). Micromagnetic SD limits are not linear in x
%     (Cych et al. 2024).
ii = find(strcmp({P.name},'Titanomagnetite'),1);
if isempty(ii), return; end
x = min(max(x,0),0.60); f = x/0.60;
TcC = @(q) 578 - 580*q - 150*q.^2;
red = @(q) (1 - 293.15./(TcC(q) + 273.15)).^0.43;
P(ii).tmX = x;
P(ii).Tc = TcC(x); P(ii).Tub = P(ii).Tc;
P(ii).density_gcm3 = 5.17 - 0.39*x;
rho = 1000*P(ii).density_gcm3;
P(ii).Ms_kAm = 480*(1 - x)*red(x)/red(0);
P(ii).Mamp = P(ii).Ms_kAm;
P(ii).Ms_Am2kg = 1000*P(ii).Ms_kAm/rho;
P(ii).chi_m3kg = (596 + (200 - 596)*f)*1e-6;
P(ii).chiAmp = P(ii).chi_m3kg*rho;
P(ii).kappaDom = P(ii).chiAmp*[1000/596 1 1 1 0.30];
P(ii).Bhalf = 50 + (70 - 50)*f;
P(ii).d_ref_nm = 60 + (100 - 60)*f;
P(ii).Keff_kJm3 = 13 + (8 - 13)*f;
P(ii).thrNm = [30 100 1000] + f*([35 150 1500] - [30 100 1000]);
P(ii).calibrationStatus = sprintf('TM%02.0f: Tc, Ms from composition; chi, Bhalf interpolated (assumption)',100*x);
end

function g = lowTemperatureMsGain(T_C,Tc_C,beta)
% Increase of Ms on cooling below 20 deg C, relative to Ms(20 deg C).
% The slope at 20 deg C is that of the high-temperature law
% (1 - T/Tc)^beta, so both parts join without a kink. The slope falls
% linearly to zero 143 deg C below, and Ms is constant from there. The 143
% deg C make Ms of magnetite rise 5.5 % between 20 deg C and the Verwey
% transition, as measured (92.8-93.6 to 98.2-98.3 Am2/kg; Ozdemir 2000).
% The same 143 deg C are assumed for the other minerals.
s = beta/max(Tc_C - 20,1);
x = min(max(20 - T_C,0),143);
g = 1 + s*x.*(1 - x/(2*143));
end

function d = verweyInFieldDrop(B_T,verweyAmp)
% Fraction of the in-field magnetization lost on cooling through the Verwey
% transition. Below it the anisotropy is much higher, so a given field no
% longer saturates magnetite and the drop is larger in weaker fields.
%   0.4 T: 7 % (6.7 and 7.5 % in two crystals; Ozdemir 2000).
%   Other fields: proportional to 1/B (assumption), limited to the drop used
%   for weak-field susceptibility, 2A/(1+A) = 33 % for magnetite.
% verweyAmp is 0.20 for magnetite; the drop scales with it for other minerals.
dMax = 2*verweyAmp/(1 + verweyAmp);
d = min(dMax,0.07*(verweyAmp/0.20)*(0.4/max(B_T,eps)));
end

function txt = titanoSummary(x)
% One-line description for the selector tooltip and status line.
q = applyTitanoComposition(struct('name','Titanomagnetite'),x);
txt = sprintf('TM%02.0f (x = %.2f): Tc %.0f deg C, Ms %.0f kA/m (%.0f Am2/kg).',100*x,x,q.Tc,q.Ms_kAm,q.Ms_Am2kg);
end

function P = addCalibratedProperties(P)
% Literature-calibrated room-temperature properties.
% After this call:
%   P.Mamp      = Ms in kA/m (volume saturation magnetization)
%   P.chiAmp    = reference volume susceptibility kappa (SI, dimensionless);
%                 negative for diamagnets
%   P.kappaDom  = kappa (SI) for the SP, SD, PSD, MD, Hard domain columns
%   P.MrsMsDom  = Mrs/Ms for the SP, SD, PSD, MD, Hard domain columns
%   P.BhalfDomMult = Bhalf multiplier per domain column (SP thermal
%                 softening; Hard). SD/PSD/MD differ through the continuous
%                 grain-size law applied to each domain's effective size
%                 (getMixtureState -> S.BhalfDom).
%   P.DPdom     = CLG dispersion (log10 field) per domain column
%   P.Bhalf     = reference median remanence coercivity (mT) of the SD (or,
%                 for hematite/goethite, Hard) population at d <= d_ref_nm
% Kernels work in volume units: sum over components of volume fraction x
% Ms (A/m) or x kappa (SI). Mass-specific values = volume value / mixture
% density. Every number below carries its source; "assumption" marks a
% teaching choice with no direct literature value.
% Ms (kA/m) [mass value, Am2/kg]:
%   magnetite 480 [~92]         Dunlop & Ozdemir 1997 Table 3.1; Dunlop 2021
%   titanomagnetite TM60 125 [~25] Dunlop & Ozdemir 1997 Table 3.1 (TM60 used
%                               as representative composition)
%   maghemite 380 [~78]         Dunlop & Ozdemir 1997 Table 3.1
%   hematite 2.5 [~0.48]        Dunlop 2021 (sec. 2)
%   goethite 0.43 [0.10]        Dekkers 1988 thesis (usual 0.025-0.15, up to 1)
%   greigite 239 [59]           Chang et al. 2008
%   pyrrhotite (Fe7S8) 80 [~17] Dunlop 2021 (sec. 7); Dekkers 1988 (8.9-20)
% Mass susceptibility chi (1e-6 m3/kg) -> kappa = chi * density:
%   magnetite SD-MD 596 (grain-size independent, Heider et al. 1996 as
%     summarized by Dearing 1999); SP 1000 (Dearing 1999, ultrafine SP)
%   titanomagnetite 200, maghemite 360 (286-440), hematite 0.6 (0.27-1.69),
%     goethite 0.7 (0.35-1.26) (Dearing 1999 Table 2.2 compilation)
%   greigite 320 (Roberts et al. 2011 Table 1); pyrrhotite 30 (10-70,
%     Dekkers 1988)
%   generic sediment silicate 0.15 (illite 0.15, prochlorite 0.157; Dearing
%     1999 Table 2.2); quartz -0.0058, calcite -0.0048 (mean -0.0053)
%   Ferrimagnet SP/SD ratio 1000/596 = 1.68 applied to all ferrimagnets
%     (assumption beyond magnetite). Hard ferrimagnetic fraction: 0.3 x SD
%     (assumption: kappa ~ Ms/Hk and Hard Bhalf = 3 x SD).
% Mrs/Ms per domain (Dunlop 2021 Table 1, magnetite): SD 0.50 (0.455 measured,
%   0.5 uniaxial ideal), PSD/vortex 0.18 (0.08-0.28), MD 0.02 (0.007-0.05),
%   SP column: 0.50 for its blocked grains, x S.stableFrac. Hard: hematite 0.60 (0.5-0.7, Ozdemir & Dunlop 2014);
%   goethite 0.50 (assumption: no saturating value exists, Rochette et al.
%   2005); ferrimagnetic Hard fraction 0.50 (SD-like, assumption).
% Coercivity Bhalf (mT) and DP (log10 field):
%   magnetite SD 50, DP 0.15 (biogenic SD 45-73, DP 0.11-0.17; Egli 2004);
%   SP column x 0.35 -> ~17 mT, DP 0.31 (pedogenic/extracellular PD/EX
%   17-18 mT, DP 0.30-0.32; Egli 2004); PSD DP 0.36 and MD DP 0.40
%   (detrital D DP 0.36, sized synthetic 0.2-0.5; Egli 2004). Size law
%   (d_ref/d)^0.27 for d > d_ref, plateau for d <= d_ref: gives ~30 mT at
%   0.4 um (detrital D 29 mT, Egli 2004) and ~10-18 mT for MD; consistent
%   with Hc falling SD -> PSD -> MD (Dunlop 2021 Table 1; Heider et al. 1987).
%   Ferrimagnetic Hard fraction x 3 (~150 mT for magnetite, near the
%   shape-anisotropy limit of elongated magnetite; assumption).
%   hematite 400 mT, DP 0.44 (red-bed hematite 417 mT, DP 0.44, Kruiver et al.
%   2001; pigmentary Hcr 220-570 mT, Ozdemir & Dunlop 2014)
%   goethite 4000 mT, DP 0.40 (1.8-6.3 T, DP 0.28-0.50; Kruiver et al. 2001)
%   greigite 70 mT (natural SD Bcr 60-86; Roberts et al. 2011)
%   pyrrhotite 95 mT at d_ref 200 nm, exponent 0.44 (B1/2 ~18-100 mT from
%   250 um to <5 um; Dekkers 1988)
%   titanomagnetite 70 mT, maghemite 55 mT: teaching values
%   (no direct literature value found; flagged in the parameter library).
%                    Ms_kAm  chi_1e-6  Bhalf   n_size  d_ref
cal = { ...
    'Magnetite',       480,   596,      50,    0.27,    60;
    'Titanomagnetite', 125,   200,      70,    0.27,   100;   % replaced by applyTitanoComposition
    'Maghemite',       380,   360,      55,    0.27,    40;
    'Hematite',        2.5,   0.6,     400,    0.25,   500;
    'Goethite',        0.43,  0.7,    4000,    0.20,  1000;
    'Greigite',        239,   320,      70,    0.27,   120;
    'Pyrrhotite',      80,    30,       95,    0.44,   200;
    'Paramag silicate', 0,    0.15,      0,    0.00,  1000;
    'Quartz/calcite',   0,   -0.0053,    0,    0.00,  1000};
status = {'calibrated','Ms calibrated (TM60); Bhalf teaching value','Ms, chi calibrated; Bhalf teaching value', ...
    'calibrated','calibrated (goethite Mrs/Ms assumed)','calibrated','calibrated', ...
    'calibrated (generic silicate choice)','calibrated'};
[P.spRelaxShare] = deal([]);   % Share of the SP susceptibility that relaxes
for ii = 1:numel(P)
    rr = find(strcmp(cal(:,1),P(ii).name),1);
    if isempty(rr), continue; end
    rho = P(ii).density_gcm3*1000;                    % kg/m3
    P(ii).Ms_kAm = cal{rr,2};
    P(ii).Ms_Am2kg = 1000*cal{rr,2}/rho;
    P(ii).chi_m3kg = cal{rr,3}*1e-6;
    P(ii).Mamp = cal{rr,2};
    P(ii).chiAmp = cal{rr,3}*1e-6*rho;                % kappa, SI
    if cal{rr,4} > 0, P(ii).Bhalf = cal{rr,4}; end
    P(ii).Hc_size_exponent = cal{rr,5};
    P(ii).d_ref_nm = cal{rr,6};
    hardOnly = ~any(P(ii).allowedDomains(2:4));   % No SD/PSD/MD columns (hematite may still have SP)
    k = abs(P(ii).chiAmp);
    if ~any(P(ii).allowedDomains(1:5))
        % paramagnetic / diamagnetic rows: no remanence-carrying columns
        P(ii).kappaDom = zeros(1,5); P(ii).MrsMsDom = zeros(1,5);
        P(ii).BhalfDomMult = ones(1,5); P(ii).DPdom = zeros(1,5);
    elseif hardOnly
        P(ii).kappaDom    = [0 0 0 0 k];
        P(ii).MrsMsDom    = [0 0 0 0 0.60];
        P(ii).BhalfDomMult = [1 1 1 1 1];
        P(ii).DPdom       = [0 0 0 0 0.44];
        if strcmp(P(ii).name,'Goethite')
            P(ii).MrsMsDom(5) = 0.50;
            P(ii).DPdom(5) = 0.40;
        end
        if P(ii).allowedDomains(1)
            % SP column of a canted antiferromagnet. kappa
            % from the Langevin initial susceptibility mu0*Ms^2*V/(3 kB T)
            % of a 20 nm hematite grain (Ms 2.5 kA/m): 2.7e-3 SI = 0.85 x
            % the bulk kappa (3.2e-3 SI). Unblocked (Mrs/Ms 0.01); coercivity
            % thermally softened as for ferrimagnetic SP (x 0.35, assumption).
            P(ii).kappaDom(1) = 0.85*k;
            P(ii).MrsMsDom(1) = P(ii).MrsMsDom(5);   % Blocked grains; the unblocked share enters through S.stableFrac
            P(ii).BhalfDomMult(1) = 0.35;
            P(ii).DPdom(1) = P(ii).DPdom(5);
            if strcmp(P(ii).name,'Goethite')
                % Antiferromagnetic bulk kappa plus the
                % Langevin term of the weak defect moment (mu0 Ms^2 V/3kT at
                % 40 nm, Ms 0.43 kA/m: 6.4e-4 SI). Only the Langevin part
                % (18 %) relaxes with frequency and field. Moments of
                % few-nm particles can be ~10 x larger (Guyodo et al. 2003).
                kLangevin = 6.4e-4;
                P(ii).kappaDom(1) = k + kLangevin;
                P(ii).spRelaxShare = kLangevin/(k + kLangevin);
            end
        end
    else
        P(ii).kappaDom    = k*[1000/596 1 1 1 0.30];
        P(ii).MrsMsDom    = [0.50 0.50 0.18 0.02 0.50];   % SP = blocked SP grains
        P(ii).BhalfDomMult = [0.35 1 1 1 3];
        P(ii).DPdom       = [0.31 0.15 0.36 0.40 0.25];
    end
    if isempty(P(ii).spRelaxShare), P(ii).spRelaxShare = 1; end
    P(ii).DP = P(ii).DPdom(2);
    if P(ii).DP <= 0, P(ii).DP = max(P(ii).DPdom); end
    P(ii).calibrationStatus = status{ii};
end
end

function s = prop(name,Mamp,chiAmp,Bhalf,DP,Tc,Twidth,Tub,VerweyAmp,MorinAmp,AlterAmp,AlterT,CoolGain,density_gcm3,magClass,allowedDomains,beta,d_ref_nm,Hc_size_exponent)
% Optional beta (Bloch-Weiss exponent). Backward-compatible
% default is 0.43 (magnetite; Dunlop & Ozdemir 1997) when the caller omits it or passes empty.
% Optional d_ref_nm and Hc_size_exponent for size-
% modulated coercivity. Backward-compatible defaults: d_ref_nm = 60 nm,
% exponent = 0 (no size dependence) when the caller omits them.
if nargin < 17 || isempty(beta) || ~isfinite(beta) || beta <= 0
    beta = 0.43;
end
if nargin < 18 || isempty(d_ref_nm) || ~isfinite(d_ref_nm) || d_ref_nm <= 0
    d_ref_nm = 60;
end
if nargin < 19 || isempty(Hc_size_exponent) || ~isfinite(Hc_size_exponent) || Hc_size_exponent < 0
    Hc_size_exponent = 0;   % default no size dependence
end
domNames = {'SP','SD','PSD','MD','Hard','Para','Dia'};
allowed = logical(allowedDomains);
compatibleText = strjoin(domNames(allowed),', ');
s = struct('name',name,'Mamp',Mamp,'chiAmp',chiAmp,'Bhalf',Bhalf,'DP',DP, ...
    'Tc',Tc,'Twidth',Twidth,'Tub',Tub,'VerweyAmp',VerweyAmp,'MorinAmp',MorinAmp, ...
    'AlterAmp',AlterAmp,'AlterT',AlterT,'CoolGain',CoolGain, ...
    'density_gcm3',density_gcm3,'magClass',magClass, ...
    'allowedDomains',allowed,'compatibleDomainsText',compatibleText, ...
    'beta_bloch',beta, ...
    'd_ref_nm',d_ref_nm,'Hc_size_exponent',Hc_size_exponent);
end

function P = addRelaxationDefaults(P)
% Default mineral anisotropy/relaxation defaults for the Neel-Brown helper.
% Values are teaching defaults and should be replaced by literature-ranged editable
% parameters in later versions. Keff is effective anisotropy energy density.
Keff = [13 8 13 9.4 0.97 13 20 0 0]; % kJ/m^3, approximate teaching defaults (at 20 C)
% Goethite 60 -> 0.97 kJ/m3, so tau(20 C) = 100 s at the
% SP/SD size measured by Jiang et al. (2026), 35 x 110 nm rods (59 nm
% equivalent sphere). It is an EFFECTIVE value for remanence blocking:
% Mossbauer data (Bocquet et al. 1992) imply smaller blocking volumes.
% Maghemite 4.7 -> 13 (as magnetite, assumption): 4.7 put the blocking size
% at 35 nm, inside its own SD window, so "SD" maghemite was unblocked.
% Hematite Keff 40 -> 9.4 kJ/m3. Chosen so that Keff*V =
% ln(100 s / 1e-9 s)*kB*T (tau = 100 s) at d = 27.5 nm, the SP/SD threshold
% of pure hematite measured by Jiang et al. (2014; Al-hematite 17.2 nm).
% Exponent n in K(T) = K(20 C) * [Ms(T)/Ms(20 C)]^n used by
% the thermal-unblocking kernel (blockingTemperatureKT).
%   n = 2 : shape anisotropy, K = Ms*Hk/2 with Hk ~ Ms (Pullaiah et al.
%           1975 magnetite nomogram). Applied to magnetite, titanomagnetite,
%           maghemite, greigite and pyrrhotite (teaching assumption for the
%           last four: no Pullaiah-specific value exists for them).
%   n = 4 : hematite (Pullaiah et al. 1975 hematite nomogram, as quoted by
%           Kent & Miller 1987). Goethite set to 4 by analogy (assumption).
Kexp = [2 2 2 4 4 2 2 0 0];
for ii = 1:numel(P)
    P(ii).Keff_kJm3 = Keff(ii);
    P(ii).Kexp_n = Kexp(ii);
    P(ii).tau0_s = 1e-9;
    P(ii).blockingObservation_s = 100;
    P(ii).KeffNote = 'Effective value for Neel-Brown tau=tau0 exp(Keff V/kBT); not a calibrated mineral parameter.';
end
end

function D = domainProperties()
% Domain names and generic domain parameters. Values that depend on the
% mineral (Mrs/Ms, kappa, coercivity, dispersion) are in
% addCalibratedProperties and armEfficiency.
D.names = {'SP','SD','PSD','MD','Hard','Para','Dia'};
% Ms is a mineral property, so it does not change with domain state.
D.Mamp = [1 1 1 1 1 0 0];
% Reversible-magnetization saturation field as a multiple of Bhalf; used
% only when a component has no susceptibility value.
D.revFieldMult = 3;
end


function e = armEfficiency(mineralName,domainIdx)
% ChiARM/SIRM (m/A) per domain column [SP SD PSD MD Hard].
%   SD 2e-3: well-dispersed SD particles exceed 1e-3 (Bishop & Egli 2011)
%     and biogenic components reach ~5e-3 (Zhang et al. 2022, citing Egli
%     2004); 2e-3 is a representative choice within that range.
%   SP (blocked, near-threshold grains) 1.3e-3: pedogenic magnetite of loess/
%     paleosols (Egli 2004; Liu et al. 2004).
%   MD 1e-4: most primary (coarse) minerals < 2e-4 (Bishop & Egli 2011).
%   PSD 4e-4: between the SD and MD values (assumption).
%   Hard column of ferrimagnets as SD (assumption); hematite and goethite
%     1e-4 (assumption: inefficient ARM carriers).
% Magnetostatic interactions reduce ARM and are not modeled.
e = [1.3e-3 2e-3 4e-4 1e-4 2e-3];
nm = lower(char(mineralName));
if contains(nm,'hematite') || contains(nm,'goethite'), e(:) = 1e-4; end
e = e(domainIdx);
end

function [kg,grp] = amsGrainTensor(Pentry,dd,shapeID,Nmin,Nmid,Nmax,dN)
% Grain-scale principal susceptibilities [long a, intermediate
% b, short c] (relative) and subfabric group of one (mineral, domain)
% component. Shape from ShapeID demagnetizing factors (Nmin = long axis).
%   MD/PSD ferrimagnets: k = 1/(N + 1/kappa_int) (normal; shape anisotropy
%     of strongly magnetic grains). kappa_int from the calibrated apparent kappa
%     of the MD column: kappa_int = kappa/(1 - kappa/3), capped at 50.
%   SD / ferrimagnetic Hard: blocked moments barely respond along the easy
%     axis -> minimum susceptibility along the long axis (inverse fabric;
%     Ferre 2002). Uniaxiality u = dN/(dN + 0.1): shape anisotropy dN*Ms
%     against a magnetocrystalline field of ~0.1 Ms (magnetite, assumption).
%     Prolate: [1-u 1 1]; platy (easy plane): [1 1 1-u]; equant isotropic.
%   SP: maximum along the easy axis: prolate [1+2u 1 1]; platy [1+u 1+u 1].
%   Hematite, pyrrhotite (all magnetic columns): basal-plane crystalline
%     anisotropy, c-axis normal to the plate: [1 1 0.01] (c = k3; Hrouda et
%     al. 1985; Martin-Hernandez & Hirt 2004; 0.01 is an assumption for the
%     very large c/basal contrast).
%   Paramagnetic silicate: oblate, P = 1.3, c = k3 (phyllosilicates;
%     Martin-Hernandez & Hirt 2003). Goethite, dia, induced Para: isotropic.
nm = lower(Pentry.name);
u = dN/(dN + 0.1);
prolate = shapeID >= 3; platy = shapeID == 2;
kg = [1 1 1]; grp = 6;
if dd == 6 && strcmpi(Pentry.magClass,'paramagnetic')
    kg = [1 1 1/1.3]; grp = 5; return;
end
if dd >= 6 || contains(nm,'goethite'), return; end
if contains(nm,'hematite') || contains(nm,'pyrrhotite')
    kg = [1 1 0.01]; grp = 4; return;
end
switch dd
    case 1
        grp = 3;
        if prolate, kg = [1+2*u 1 1]; elseif platy, kg = [1+u 1+u 1]; end
    case {2,5}
        grp = 2;
        if prolate, kg = [1-u 1 1]; elseif platy, kg = [1 1 1-u]; end
        kg = max(kg,0.02);
    otherwise
        grp = 1;
        kapp = Pentry.kappaDom(min(dd,4));
        if kapp >= 2.9, kint = 50; else, kint = kapp/max(1 - kapp/3,1e-3); end
        kint = min(max(kint,0.05),50);
        kg = 1./([Nmin Nmid Nmax] + 1/kint);
end
end

function [deltaN,Nmin,Nmid,Nmax,aspectText] = shapeEllipsoidProperties(shapeID)
% Approximate particle-shape demagnetizing-factor contrast from ShapeID.
% ShapeID aspect-ratio presets are a first physical proxy, not measured grain shapes.
shapeID = min(max(round(shapeID(:)),1),4);
n = numel(shapeID);
deltaN = zeros(n,1); Nmin = zeros(n,1); Nmid = zeros(n,1); Nmax = zeros(n,1);
aspectText = cell(n,1);
for ii = 1:n
    switch shapeID(ii)
        case 1
            N = [1/3 1/3 1/3]; aspectText{ii} = 'equant 1:1:1';
        case 2
            % oblate/platy spheroid, a=b>c
            ar = 3; aspectText{ii} = 'platy oblate 3:3:1';
            N = demagOblate(ar);
        case 3
            % prolate/elongated spheroid, a>b=c
            ar = 3; aspectText{ii} = 'elongated prolate 3:1:1';
            N = demagProlate(ar);
        otherwise
            ar = 8; aspectText{ii} = 'needle/chain prolate 8:1:1';
            N = demagProlate(ar);
    end
    Ns = sort(N(:));
    Nmin(ii)=Ns(1); Nmid(ii)=Ns(2); Nmax(ii)=Ns(3);
    deltaN(ii)=Nmax(ii)-Nmin(ii);
end
end

function N = demagProlate(ar)
% Prolate spheroid with long axis a=ar, transverse b=c=1.
ar = max(ar,1+eps);
e = sqrt(1 - 1/ar^2);
Nlong = (1-e^2)/(2*e^3) * (log((1+e)/(1-e)) - 2*e);
Ntrans = (1-Nlong)/2;
N = [Nlong Ntrans Ntrans];
end

function N = demagOblate(ar)
% Oblate spheroid with a=b=ar, short axis c=1.
ar = max(ar,1+eps);
e = sqrt(ar^2 - 1);
Nshort = ((1+e^2)/(e^3)) * (e - atan(e));
Nplane = (1-Nshort)/2;
N = [Nplane Nplane Nshort];
end

function a = shapeAnisotropy(shapeID)
map = [0.03 0.22 0.48 0.75];
shapeID = min(max(round(shapeID),1),4);
a = map(shapeID)';
end




function Tb_C = blockingTemperatureKT(sizeNm, Keff20_kJm3, tau0_s, Tobs_s, Tref_C, beta, nK, Troom_C)
% Neel-Brown blocking temperature with a
% temperature-dependent anisotropy, as in the Pullaiah et al. (1975)
% nomograms. Solves, for every grain size, the blocking condition
%   K(Tb) * V / (k_B * Tb) = ln(Tobs / tau0)
%   K(T)  = K20 * [ m(T) / m(Troom) ]^n,   m(T) = (1 - T/Tref)^beta
% where K20 is the effective anisotropy energy density at room temperature
% (prop field Keff_kJm3), Tref is the remanence ceiling (prop field Tub;
% equal to Tc for magnetite/hematite), beta is the per-mineral Bloch-Weiss
% exponent and n is the anisotropy exponent (prop field Kexp_n:
% 2 for shape anisotropy, 4 for hematite). V = (pi/6) d^3.
% The left-hand side decreases monotonically with T and vanishes at Tref,
% so Tb < Tref always (no artificial cap needed) and coarse grains approach
% Tref asymptotically while staying sensitive to Tobs, as in the nomograms.
% Solved by vectorized bisection on [1 K, Tref]. Grains that are unblocked
% even at 1 K return about -272 C. Rows with K20 <= 0 return -273.15 C.
% Inputs are in nm, kJ/m^3, s, deg C. Output in deg C, same size as sizeNm.
% References: Neel (1949); Pullaiah, Irving, Buchan & Dunlop (1975) EPSL 28,
% 133-143, doi:10.1016/0012-821X(75)90221-6; Kent & Miller (1987) GRL 14,
% 327-330, doi:10.1029/GL014i004p00327; Dunlop & Ozdemir (1997) ch. 8.
    kB = 1.380649e-23;
    sz = size(sizeNm);
    d  = max(double(sizeNm(:)),0.5);
    K20 = max(double(Keff20_kJm3),0)*1e3;
    TrefK = double(Tref_C) + 273.15;
    if K20 <= 0 || TrefK <= 2
        Tb_C = -273.15*ones(sz); return;
    end
    TroomK = min(double(Troom_C) + 273.15, 0.999*TrefK);
    L  = max(log(max(double(Tobs_s),1e-6)/max(double(tau0_s),1e-15)),1);
    V  = (pi/6).*(d.*1e-9).^3;
    m20 = (1 - TroomK/TrefK)^beta;
    lo = ones(size(V)); hi = TrefK*ones(size(V));
    for it = 1:45
        mid = 0.5*(lo + hi);
        mT  = max(1 - mid./TrefK,0).^beta;
        g   = K20.*(mT./m20).^nK.*V./(kB.*mid) - L;
        blocked = g > 0;             % still blocked at mid -> Tb lies above mid
        lo(blocked)  = mid(blocked);
        hi(~blocked) = mid(~blocked);
    end
    Tb_C = reshape(0.5*(lo + hi) - 273.15, sz);
end

function m = weightedMedianTb(Tb, w)
% Weighted median of blocking temperatures (deg C); NaN if no weight.
    Tb = Tb(:); w = max(w(:),0);
    if isempty(Tb) || sum(w) <= 0, m = NaN; return; end
    [Tb,o] = sort(Tb); c = cumsum(w(o));
    m = Tb(find(c >= 0.5*c(end),1,'first'));
end


function k = kappaOf(Pi,dd)
% Volume susceptibility (SI) of domain column dd of mineral Pi.
% Columns 1-5 use the calibrated P.kappaDom; Para/Dia use |P.chiAmp|.
if dd <= 5 && isfield(Pi,'kappaDom')
    k = Pi.kappaDom(dd);
else
    k = abs(Pi.chiAmp);
end
end

function m = coercivityFromSize(dNm, d_ref_nm, exponent)
% Continuous grain-size law for remanence coercivity,
%   m = (d_ref/d)^exponent for d > d_ref,   m = 1 for d <= d_ref,
% clipped at 0.1. The
% plateau below d_ref follows Dunlop (2021, Table 1): magnetite coercivity
% is highest for SD grains and is LOWER, not higher, for 0.025-0.065 um
% grains (thermal activation), which the SP column represents separately
% (Bhalf x 0.35). Above d_ref, exponent 0.27 for the magnetite family
% reproduces ~30 mT at 0.4 um (detrital magnetite, Egli 2004) and
% 10-18 mT for MD sizes (Dunlop 2021; Heider et al. 1987).
dNm = max(double(dNm),1);
d_ref_nm = max(double(d_ref_nm),1);
m = ones(size(dNm));
big = dNm > d_ref_nm;
m(big) = (d_ref_nm./dNm(big)).^max(double(exponent),0);
m = max(m,0.1);
end



function flag = susceptibilityDispersionFlag(chiLF,chiKLY,chiHF,dropLF_KLY,dropKLY_HF)
tol = 0.01*max(abs([chiLF chiKLY chiHF 1]));
if abs(chiLF-chiKLY) < tol && abs(chiKLY-chiHF) < tol
    flag = 'flat';
elseif chiLF >= chiKLY-tol && chiKLY >= chiHF-tol
    if abs(dropLF_KLY-dropKLY_HF) <= max(2,0.35*max(abs([dropLF_KLY dropKLY_HF])))
        flag = 'smooth decrease';
    elseif dropLF_KLY > dropKLY_HF
        flag = 'stronger LF-to-KLY drop';
    else
        flag = 'stronger KLY-to-HF drop';
    end
else
    flag = 'inconsistent three-frequency pattern';
end
end



function cls = dayPlotClass(mrsMs,hcrHc,scheme)
% Day-plot fields from the published limits.
%   Day et al. (1977), as reported by Roberts et al. (2018):
%       SD  Mrs/Ms >= 0.5 and Hcr/Hc <= 1.5; MD Mrs/Ms <= 0.1 and Hcr/Hc >= 4;
%       PSD in between (0.1-0.5 and 1.5-4).
%   Dunlop (2002), magnetite: SD 0.5 / 2; MD 0.02 / 5.
% Points outside these boxes are reported as outside the fields. Teaching
% proxy only: mixtures, SP grains and interactions make it non-unique.
if nargin < 3 || isempty(scheme), scheme = 'Day et al. (1977)'; end
if ~isfinite(mrsMs) || ~isfinite(hcrHc) || mrsMs <= 0 || hcrHc <= 0
    cls = 'undefined'; return;
end
if strcmp(scheme,'Dunlop (2002)')
    lim = [0.5 2 0.02 5];
else
    lim = [0.5 1.5 0.1 4];
end
if mrsMs >= lim(1) && hcrHc <= lim(2)
    cls = 'SD field';
elseif mrsMs <= lim(3) && hcrHc >= lim(4)
    cls = 'MD field';
elseif mrsMs > lim(3) && mrsMs < lim(1) && hcrHc > lim(2) && hcrHc < lim(4)
    cls = 'PSD field (or SD+MD mixture)';
else
    cls = 'outside the named fields';
end
if strcmp(scheme,'Both')
    c2 = dayPlotClass(mrsMs,hcrHc,'Dunlop (2002)');
    if ~strcmp(c2,cls), cls = [cls ' (Day 1977); ' c2 ' (Dunlop 2002)']; end
end
end

function txt = chiHInterpretation(kHdPct,spPct,paraPct,diaPct)
% Interpretation from kHd = [k(300)-k(30)]/k(300) (Hrouda et
% al. 2006; ranges from Clark 2016). Conservative and non-unique.
if ~isfinite(kHdPct), kHdPct = 0; end
if kHdPct < -1
    trend = 'chi decreases with field: SP grains near the blocking size (Langevin) are likely';
elseif kHdPct < 1
    trend = 'field-independent within ~1 %: magnetite, SD/fine PSD grains or para/dia dominate; chi and AMS do not depend on the bridge field';
elseif kHdPct < 5
    trend = 'weak Rayleigh increase: MD magnetite, minor Ti-rich titanomagnetite or fine pyrrhotite';
elseif kHdPct < 20
    trend = 'clear Rayleigh increase: Ti-rich titanomagnetite (near TM60) or pyrrhotite likely';
else
    trend = 'strong increase: coarse pyrrhotite or multidomain hematite; AMS and chi depend on the bridge field';
end
if spPct > 30
    add = 'SP grains carry much of the low-field chi.';
elseif paraPct + diaPct > 50
    add = 'para/dia minerals dilute the field dependence of the magnetic fraction.';
else
    add = 'the magnetic fraction dominates the low-field chi.';
end
txt = [trend '; ' add];
end

function kHd = rayleighKHd(mineralName,domainIdx,dEffNm,tmX)
% Field-dependence parameter kHd = [k(300 A/m)-k(30 A/m)]/
% k(300 A/m) (fraction) of one wall-bearing component, from Clark (2016)
% (dilute rocks, N = 1/3): pure magnetite < 1 %; moderately Ti-rich
% titanomagnetite ~20 % (Jackson et al. 1998: maximum near TM60);
% pyrrhotite 4 % at 30 um to 45 % at 250 um (power law, exponent 1.14);
% large hematite crystals 62-73 % (65 % used for >= 1 mm; 0 for SD hematite
% below 15 um, log ramp between - assumption). PSD = half of MD
% (assumption); SP, SD and goethite 0.
kHd = 0;
if domainIdx <= 2, return; end
nm = lower(char(mineralName));
dUm = max(dEffNm,1)/1000;
if contains(nm,'titanomagnetite')
    if nargin < 4 || ~isfinite(tmX), tmX = 0.60; end
    mdK = 0.005 + (0.20 - 0.005)*min(tmX/0.60,1);   % Linear from TM0 to TM60 (assumption)
elseif contains(nm,'magnetite') || contains(nm,'maghemite') || contains(nm,'greigite')
    mdK = 0.005;
elseif contains(nm,'pyrrhotite')
    mdK = min(0.45, 0.04*(dUm/30)^1.14);
elseif contains(nm,'hematite')
    if domainIdx ~= 5 || dUm <= 15, return; end
    kHd = min(0.65, 0.65*log(dUm/15)/log(1000/15));
    return;
else
    return;
end
switch domainIdx
    case 3, kHd = 0.5*mdK;
    case 4, kHd = mdK;
    otherwise, kHd = 0;   % ferrimagnetic Hard (SD-like) fraction
end
end

function He = rayleighHeff(H)
% Effective Rayleigh field. Smooth onset (chi constant below
% ~10-100 A/m; Jackson et al. 1998) and a taper above Hr = 600 A/m so the
% linear law does not over-extrapolate: TM60-like grains reach ~1.6 x the
% initial chi at 2000 A/m (Jackson et al. 1998: up to ~2 x) and coarse
% pyrrhotite ~+130 % at 450 A/m (Hrouda et al. 2006: up to ~150 %).
% Hr is a teaching assumption.
Hr = 600;
He = Hr*tanh((sqrt(H.^2 + 30^2) - 30)/Hr);
end

function beta = rayleighBetaFromKHd(kHd)
% Rayleigh slope beta (per A/m) such that chi = chi_i*(1 + beta*Heff(H))
% reproduces kHd = [k(300)-k(30)]/k(300).
a = rayleighHeff(300); b = rayleighHeff(30);
kHd = min(max(kHd,0),0.9);
beta = kHd/max((a - b) - kHd*a,eps);
end

function r = langevinChordRatio(x)
% 3*L(x)/x, L = coth(x) - 1/x (Langevin); 1 at x -> 0.
x = abs(x);
r = ones(size(x));
big = x > 1e-3;
r(big) = 3*(coth(x(big)) - 1./x(big))./x(big);
r(~big) = 1 - x(~big).^2/15;
end




function Hc = estimateHc(H,M)
idx = find(M(1:end-1).*M(2:end) <= 0,1,'first');
if isempty(idx)
    Hc = NaN;
else
    Hc = abs(interp1(M(idx:idx+1),H(idx:idx+1),0,'linear','extrap'));
end
end

function Mr = estimateAtH0(H,M)
idx = find(H(1:end-1).*H(2:end) <= 0,1,'last');
if isempty(idx)
    Mr = NaN;
else
    Mr = abs(interp1(H(idx:idx+1),M(idx:idx+1),0,'linear','extrap'));
end
end


function F = clgCDF(B,Bhalf,DP)
% Cumulative log-Gaussian coercivity helper. Bhalf is the median acquisition
% field and DP is the standard deviation in log10(field). This is the shared
% CLG representation used by all remanence and hysteresis kernels.
B = max(abs(B),1e-9);
Bhalf = max(Bhalf,1e-9);
DP = max(DP,0.02);
F = 0.5*(1 + erf((log10(B)-log10(Bhalf))./(sqrt(2)*DP)));
F = min(max(F,0),1);
end

function f = clgWindowFraction(Blo,Bhi,Bhalf,DP)
% Fraction of a CLG coercivity distribution acquired/overwritten between fields.
Blo = max(Blo,0);
Bhi = max(Bhi,Blo);
f = clgCDF(Bhi,Bhalf,DP) - clgCDF(max(Blo,1e-9),Bhalf,DP);
f = min(max(f,0),1);
end

function [fSoft,fMed,fHard] = lowrieVectorFractions(Bhalf,DP,Bsoft,Bmed,Bhard)
% Three-axis IRM (Lowrie 1990) for an assemblage of randomly
% oriented uniaxial grains. Fields Bhard (z), Bmed (y), Bsoft (x) are applied
% in turn to an initially demagnetized state; a grain with easy axis e and
% moment s*e reverses when s*(e.u) < 0 and B >= Hk*h(psi), with the
% Stoner-Wohlfarth astroid h(psi) = (cos^(2/3) psi + sin^(2/3) psi)^(-3/2)
% (Stoner & Wohlfarth 1948). Hk follows a log-normal with log10 s.d. = DP,
% scaled so that a single-axis IRM has its median at Bhalf (same CLG as
% Tabs 5 and 7). Returns the remanence along x (soft), y (medium), z (hard)
% as fractions of a saturating single-axis IRM. Deterministic: 600 Fibonacci
% directions x 21 quantiles, both initial signs.
persistent Edir zq betaCache
if isempty(Edir)
    nDir = 600; k = (0:nDir-1)' + 0.5;
    ph = acos(1 - 2*k/nDir); th = pi*(1 + sqrt(5))*k;
    Edir = [cos(th).*sin(ph), sin(th).*sin(ph), cos(ph)];
    nQ = 21; pq = ((1:nQ) - 0.5)/nQ;
    zq = sqrt(2)*erfinv(2*pq - 1);
    betaCache = containers.Map('KeyType','double','ValueType','double');
end
DP = max(DP,0.02); Bhalf = max(Bhalf,1e-6);
key = round(DP*1000)/1000;
if isKey(betaCache,key)
    beta = betaCache(key);
else
    % median of a single-axis IRM for unit-median Hk quantiles
    Hq = 10.^(DP*zq);
    Bgrid = logspace(-2,2,161);
    fz = zeros(size(Bgrid));
    for kb = 1:numel(Bgrid)
        r = lowrieSequence(Edir,Hq,[0 0 1],Bgrid(kb));
        fz(kb) = r(3);
    end
    [fzU,iu] = unique(fz);
    beta = interp1(fzU,Bgrid(iu),0.5,'linear','extrap');
    betaCache(key) = beta;
end
Hk = Bhalf*10.^(DP*zq)/beta;
r = lowrieSequence(Edir,Hk,[0 0 1; 0 1 0; 1 0 0],[Bhard Bmed Bsoft]);
fSoft = max(r(1),0); fMed = max(r(2),0); fHard = max(r(3),0);
end

function r = lowrieSequence(Edir,Hk,Udirs,Bvals)
% Remanence (x,y,z) / 0.5 after applying fields Bvals(k) along Udirs(k,:)
% in turn, averaged over both initial moment signs.
Hk = Hk(:)';
acc = zeros(1,3);
for s0 = [1 -1]
    s = s0*ones(size(Edir,1),numel(Hk));
    for kf = 1:size(Udirs,1)
        pr = Edir*Udirs(kf,:)';
        c = min(abs(pr),1); sn = sqrt(max(1 - c.^2,0));
        hsw = (c.^(2/3) + sn.^(2/3)).^(-1.5);
        flip = (s.*pr < 0) & (Bvals(kf) >= hsw*Hk);
        s(flip) = -s(flip);
    end
    for ax = 1:3
        acc(ax) = acc(ax) + mean(mean(s.*Edir(:,ax)));
    end
end
r = (acc/2)/0.5;
end

function [tau_s,log10tau,stableFactor] = neelBrownRelaxation(sizeNm,Pentry,tempC,obsTime_s)
% Neel-Brown relaxation helper: tau = tau0 * exp(Keff V / kBT).
% Diameter is approximated as an equivalent-volume sphere. stableFactor is a
% smooth proxy for whether SP grains can carry stable remanence over obsTime_s.
if nargin < 3 || isempty(tempC), tempC = 20; end
if nargin < 4 || isempty(obsTime_s), obsTime_s = 100; end
kB = 1.380649e-23;
TK = max(1,tempC + 273.15);
d_m = max(sizeNm,0.01)*1e-9;
V = (pi/6).*d_m.^3;
if isfield(Pentry,'Keff_kJm3')
    K = max(Pentry.Keff_kJm3,0)*1e3;
else
    K = 0;
end
if isfield(Pentry,'tau0_s') && isfinite(Pentry.tau0_s) && Pentry.tau0_s > 0
    tau0 = Pentry.tau0_s;
else
    tau0 = 1e-9;
end
lnTau = log(tau0) + (K.*V)./(kB*TK);
lnTau = min(max(lnTau,-80),80);
tau_s = exp(lnTau);
log10tau = log10(max(tau_s,realmin));
logObs = log10(max(obsTime_s,realmin));
stableFactor = 1./(1 + exp(-3*(log10tau - logObs)));
stableFactor = min(max(stableFactor,0),1);
end


function xCross = crossingX(x,y,y0)
x = x(:); y = y(:);
if numel(x) < 2 || all(~isfinite(y))
    xCross = NaN; return;
end
idx = find((y(1:end-1)-y0).*(y(2:end)-y0) <= 0,1,'first');
if isempty(idx)
    xCross = NaN;
else
    yy = y(idx:idx+1); xx = x(idx:idx+1);
    if abs(diff(yy)) < eps
        xCross = mean(xx);
    else
        xCross = interp1(yy,xx,y0,'linear','extrap');
    end
end
end

function y = normalizeToMax(x)
scale = max(abs(x));
if scale <= 0
    scale = 1;
end
y = x./scale;
end




function txt = firstPeakText(peakX,unitLabel)
if isempty(peakX) || all(~isfinite(peakX))
    txt = 'n/a';
else
    txt = sprintf('%.1f %s',peakX(1),unitLabel);
end
end

function txt = signedPeakSummary(posX,negX,unitLabel)
parts = {};
if ~isempty(posX)
    parts{end+1} = sprintf('+ %.1f %s',posX(1),unitLabel); %#ok<AGROW>
end
if ~isempty(negX)
    parts{end+1} = sprintf('- %.1f %s',negX(1),unitLabel); %#ok<AGROW>
end
if isempty(parts)
    txt = 'n/a';
else
    txt = strjoin(parts,' | ');
end
end

function T = warningsToTable(W)
if isempty(W)
    Severity = "OK";
    Message = "No instrument-limit warnings for current settings.";
else
    Severity = repmat("Warning",numel(W),1);
    Message = string(W(:));
end
T = table(Severity,Message);
end


function T = thermalMarkerLibrary()
% Cited/reference thermal and low-temperature markers used in Tabs 8-11.
% These markers are interpretation aids, not automatic mineral identifications.
Mineral = {'Magnetite'; 'Hematite'; 'Fe sulfides / alteration'; 'Goethite'; ...
           'Pyrrhotite'; 'Greigite'; 'Titanomagnetite'; 'Maghemite / titanomaghemite'};
MarkerType = {'Verwey transition'; 'Morin transition'; 'broad alteration/unblocking interval'; ...
              'dehydration / alteration interval'; 'Curie / unblocking, variable'; ...
              'thermal alteration / unblocking, variable'; 'Curie temperature, Ti-dependent'; ...
              'alteration / inversion, variable'};
Center_C = [-153; -10; 325; 310; 320; 330; 350; 400];
Min_C = [-160; -30; 250; 260; 300; 300; 150; 250];
Max_C = [-145; 20; 350; 360; 330; 350; 580; 650];
ShortLabel = {'Verwey'; 'Morin'; 'Fe sulfides'; 'Goethite'; 'Pyrrhotite'; 'Greigite'; 'Ti-magnetite'; 'Maghemite'};
PlotDefault = [true; true; true; false; false; false; false; false];
ApplicableTabs = {'chi(T), M(T)'; 'chi(T)'; 'thermal, chi(T), M(T), Lowrie'; ...
                  'thermal, Lowrie'; 'thermal, chi(T), M(T), Lowrie'; ...
                  'thermal, chi(T), M(T), Lowrie'; 'chi(T), M(T), thermal'; ...
                  'chi(T), M(T), thermal'};
Caveat = {'Suppressed/shifted by oxidation, impurities, small size and stress'; ...
          'Suppressed/shifted by substitutions, small size, defects and strain'; ...
          'Broad interval; includes sulfide alteration and is not diagnostic alone'; ...
          'Heating can dehydrate/alter goethite and create new phases'; ...
          'Depends on composition/polytype and alteration during heating'; ...
          'Thermal behavior is variable and alteration-prone'; ...
          'Curie temperature varies strongly with Ti content, oxidation and thermal history'; ...
          'May invert/alter during heating; transition can be obscured'};
SourceKey = {'Dunlop & Özdemir; Verwey literature'; ...
             'Dunlop & Özdemir; hematite/Morin literature'; ...
             'Roberts et al.; greigite/pyrrhotite thermal behavior'; ...
             'Dekkers 1990; Özdemir & Dunlop 2000'; ...
             'Roberts et al.; pyrrhotite thermal behavior'; ...
             'Roberts et al.; greigite thermal behavior'; ...
             'Dunlop & Özdemir; Bowles/Jackson titanomagnetite work'; ...
             'Dunlop & Özdemir; maghemite/titanomaghemite alteration work'};
T = table(string(Mineral),string(MarkerType),Center_C,Min_C,Max_C,string(ShortLabel), ...
    PlotDefault,string(ApplicableTabs),string(Caveat),string(SourceKey), ...
    'VariableNames',{'Mineral','MarkerType','Center_C','Min_C','Max_C','ShortLabel', ...
    'PlotDefault','ApplicableTabs','Caveat','SourceKey'});
end


function plotAMSEllipsoid(ax,K1,K2,K3)
% Plot a simple AMS ellipsoid proxy with principal axes.
% The radii are proportional to sqrt(Ki) after positive shifting.
vals = [K1 K2 K3];
vals(~isfinite(vals)) = 1;
vals = vals - min(vals) + 0.05*max(abs(vals)+eps);
if max(vals) <= eps, vals = [1 1 1]; end
r = sqrt(vals./max(vals));
[x,y,z] = sphere(40);
cla(ax);
surf(ax,r(1)*x,r(2)*y,r(3)*z, ...
    'FaceAlpha',0.35,'EdgeAlpha',0.10,'FaceColor',[0.45 0.65 0.85]);
hold(ax,'on');
plot3(ax,[-r(1) r(1)],[0 0],[0 0],'r-','LineWidth',2.2);
plot3(ax,[0 0],[-r(2) r(2)],[0 0],'g-','LineWidth',2.2);
plot3(ax,[0 0],[0 0],[-r(3) r(3)],'b-','LineWidth',2.2);
text(ax,1.08*r(1),0,0,'K1','Color','r','FontWeight','bold');
text(ax,0,1.08*r(2),0,'K2','Color','g','FontWeight','bold');
text(ax,0,0,1.08*r(3),'K3','Color','b','FontWeight','bold');
hold(ax,'off');
axis(ax,'equal'); grid(ax,'on');
view(ax,35,25);
xlabel(ax,'K1 axis'); ylabel(ax,'K2 axis'); zlabel(ax,'K3 axis');
end

function addThermalMarkers(ax,markerSet)
T = thermalMarkerLibrary();
switch lower(markerSet)
    case {'thermal_demag','thermal','lowrie'}
        keepLabels = ["Fe sulfides","Mt","Hm"];
        % build from library plus two canonical high-temperature references
        centers = [325 580 675];
        labels = {'Fe sulfides','Mt','Hm'};
    case {'full_chit'}
        centers = [-153 -10 325 580 675];
        labels = {'Verwey','Morin','Fe sulfides','Mt','Hm'};
    case {'mt'}
        centers = [-153 -10 325 580 675];
        labels = {'Verwey','Morin','Fe sulfides','Mt','Hm'};
    otherwise
        idx = T.PlotDefault;
        centers = T.Center_C(idx)';
        labels = cellstr(T.ShortLabel(idx));
end
holdState = ishold(ax);
hold(ax,'on');
for ii = 1:numel(centers)
    try
        xline(ax,centers(ii),':',labels{ii},'LabelOrientation','horizontal');
    catch
        xline(ax,centers(ii),':');
    end
end
if ~holdState
    hold(ax,'off');
end
end


function T = instrumentRegistrySummaryTable(IR)
rows = {
    IR.KLY5.name, 'frequency', sprintf('%.0f',IR.KLY5.frequency_Hz), 'Hz', IR.KLY5.source;
    IR.KLY5.name, 'field amplitude min-max', sprintf('%.0f-%.0f',IR.KLY5.field_Apm_peak_min,IR.KLY5.field_Apm_peak_max), 'A/m peak', IR.KLY5.source;
    IR.KLY5.name, 'sensitivity at 400 A/m', sprintf('%.2g',IR.KLY5.sensitivity_SI_at_400Apm), 'SI', IR.KLY5.source;
    IR.CS4.name, 'temperature range', sprintf('%.0f-%.0f',IR.CS4.temperature_C_min,IR.CS4.temperature_C_max), 'deg C', IR.CS4.source;
    IR.CSL.name, 'temperature range', sprintf('%.0f-%.0f',IR.CSL.temperature_C_min,IR.CSL.temperature_C_max), 'deg C', IR.CSL.source;
    IR.LDA5PAM1.name, 'AF peak maximum', sprintf('%.0f',IR.LDA5PAM1.AF_mT_peak_max), 'mT', IR.LDA5PAM1.source;
    IR.LDA5PAM1.name, 'ARM DC bias maximum', sprintf('%.0f',IR.LDA5PAM1.ARM_DC_uT_max), 'uT', IR.LDA5PAM1.source;
    IR.LDA5PAM1.name, 'PAM1 pulse field range', sprintf('%.0f-%.0f',IR.LDA5PAM1.PAM1_pulse_mT_min,IR.LDA5PAM1.PAM1_pulse_mT_max), 'mT', IR.LDA5PAM1.source;
    IR.MS2.name, 'MS2B LF/HF', sprintf('%.0f / %.0f',IR.MS2.MS2B_LF_Hz,IR.MS2.MS2B_HF_Hz), 'Hz', IR.MS2.source;
    IR.MS2.name, 'chi_fd formula', IR.MS2.MS2B_chiFD_formula, 'percent', IR.MS2.source;
    IR.VFTB.name, 'electromagnet maximum field', sprintf('%.0f',IR.VFTB.field_mT_max_electromagnet), 'mT', IR.VFTB.source;
    IR.VFTB.name, 'electromagnet temperature range', sprintf('%.0f-%.0f',IR.VFTB.temperature_C_min_electromagnet,IR.VFTB.temperature_C_max_electromagnet), 'deg C', IR.VFTB.source;
    IR.VFTB.name, 'FORC capability', string(IR.VFTB.FORC_capable), 'logical', IR.VFTB.source;
    IR.VFTB.name, 'field at 30 A (LAMP calibration)', sprintf('%.0f',IR.VFTB.field_mT_LAMP_at_30A), 'mT', 'LAMP field calibration, October 2025';
    IR.JR6.name, 'sensitivity high/low speed', sprintf('%.2g / %.2g',IR.JR6.sensitivity_Aperm,IR.JR6.sensitivity_lowSpeed_Aperm), 'A/m', IR.JR6.source;
    IR.TD48.name, 'nominal maximum temperature', sprintf('%.0f',IR.TD48.temperature_C_max_nominal), 'deg C', IR.TD48.source;
    IR.IM1030.name, 'practical maximum pulse field', sprintf('%.0f',IR.IM1030.pulse_mT_max), 'mT', IR.IM1030.source;
    };
Instrument = string(rows(:,1));
Parameter = string(rows(:,2));
Value = string(rows(:,3));
Units = string(rows(:,4));
Source = string(rows(:,5));
T = table(Instrument,Parameter,Value,Units,Source);
end

function IR = instrumentRegistry()
% LAMP instrument registry, checked against the manufacturer documents.
% Values centralize GUI limits, validation messages, Help-tab equipment
% notes, and export metadata. Priority of the sources: (1) manual of the
% instrument, (2) website or brochure of the manufacturer, (3) articles.
% Full list with sources: docs/LAMP_EQUIPMENT.md.
IR = struct();

IR.KLY5.name = 'AGICO KLY5-A Kappabridge';
IR.KLY5.frequency_Hz = 1220;
IR.KLY5.field_Apm_peak_min = 5;
IR.KLY5.field_Apm_peak_max = 750;
IR.KLY5.field_homogeneity_percent = 0.2;
IR.KLY5.sensitivity_SI_at_400Apm = 20e-9;
IR.KLY5.range_SI_at_750Apm = 0.5;
IR.KLY5.range_SI_at_400Apm = 1.0;
IR.KLY5.nominal_specimen_volume_cm3 = 10;
IR.KLY5.pickup_inner_diameter_mm = 43;
IR.KLY5.operating_temperature_C_min = 15;
IR.KLY5.operating_temperature_C_max = 35;
IR.KLY5.specimen_cylinder_diameter_mm = 25.4;
IR.KLY5.specimen_cylinder_length_mm = 22.0;
IR.KLY5.specimen_cube_mm = 20;
IR.KLY5.static_fragments_volume_cm3_max = 40;
IR.KLY5.attachments = {'CS4 high-temperature furnace','CS-L low-temperature apparatus','classical rotator (three positions)'};
IR.KLY5.source = 'AGICO KLY5 User Manual v1.0.1, sections 1.3-2.5';

IR.CS4.name = 'AGICO CS4 high-temperature furnace apparatus';
IR.CS4.temperature_C_min = 20;
IR.CS4.temperature_C_max = 700;
IR.CS4.temperature_accuracy_C = 2;
IR.CS4.sensitivity_SI = 1e-7;
IR.CS4.nominal_specimen_volume_cm3 = 0.25;
IR.CS4.vessel_inner_diameter_mm = 6;
IR.CS4.measurements_per_curve_min = 500;
IR.CS4.measurements_per_curve_max = 700;
IR.CS4.atmosphere = {'air','argon'};
IR.CS4.source = 'AGICO KLY5 User Manual v1.0.1, section 2.4';

IR.CSL.name = 'AGICO CS-L low-temperature cryostat apparatus';
IR.CSL.temperature_C_min = -192;
IR.CSL.temperature_C_max = 0;
IR.CSL.temperature_accuracy_C = 2;
IR.CSL.sensitivity_SI = 1e-7;
IR.CSL.nominal_specimen_volume_cm3 = 0.25;
IR.CSL.vessel_inner_diameter_mm = 6;
IR.CSL.requires_CS4 = true;
IR.CSL.consumables = 'liquid nitrogen; argon gas to expel it from the cryostat';
IR.CSL.source = 'AGICO KLY5 User Manual v1.0.1, section 2.5';

IR.LDA5PAM1.name = 'AGICO LDA5/PAM1 AF demagnetizer, anhysteretic and pulse magnetizer';
IR.LDA5PAM1.AF_mT_peak_min = 0;
IR.LDA5PAM1.AF_mT_peak_max = 200;                     % fast and extra fast decay
IR.LDA5PAM1.AF_mT_peak_max_medium = 150;              % medium decay, about 1.5 mT/s
IR.LDA5PAM1.AF_mT_peak_max_slow = 100;                % slow decay, about 1 mT/s
IR.LDA5PAM1.AF_frequency_Hz_approx = 43;
IR.LDA5PAM1.ACmax_plateau_s_min = 0;
IR.LDA5PAM1.ACmax_plateau_s_max = 30;
IR.LDA5PAM1.ARM_DC_uT_min = 0;
IR.LDA5PAM1.ARM_DC_uT_max = 500;
IR.LDA5PAM1.ARM_DC_uT_recommended_linear_max = 100;   % rock-magnetic practice, not an instrument limit
IR.LDA5PAM1.PAM1_pulse_mT_min = 1;
IR.LDA5PAM1.PAM1_pulse_mT_max = 20;
IR.LDA5PAM1.PAM1_pulse_s_min = 0.01;
IR.LDA5PAM1.PAM1_pulse_s_max = 10;
IR.LDA5PAM1.PAM1_pulse_count_max = 10;
IR.LDA5PAM1.specimen_cube_mm = [20 23.5];
IR.LDA5PAM1.specimen_cylinder_diameter_mm = 25.4;
IR.LDA5PAM1.specimen_cylinder_height_mm = 23.5;
IR.LDA5PAM1.direction_modes = {'tumbling','three axes','principal axes','User mode 18 directions','A/B/C/D/P anisotropy modes'};
IR.LDA5PAM1.note = 'ARM and weak pulses need the PAM1, an optional unit of the LDA5 (planned at LAMP).';
IR.LDA5PAM1.source = 'AGICO LDA5/PAM1 User Manual v1.2.2, sections 5.3-5.5 and 7.1';

IR.MS2.name = 'Bartington MS2 with MS2B dual-frequency sensor';
IR.MS2.measurement_is_nondestructive = true;
IR.MS2.units_note = 'SI or CGS; c_CGS = c_SI/(4*pi) for susceptibility.';
IR.MS2.MS2B_LF_Hz = 465;
IR.MS2.MS2B_HF_Hz = 4650;
IR.MS2.MS2B_frequency_tolerance_percent = 1;
IR.MS2.MS2B_field_uT_peak = 250;                      % +/- 10 %, about 200 A/m
IR.MS2.MS2B_frequency_ratio = 10;
IR.MS2.MS2B_chiFD_formula = '100*(chiLF-chiHF)/chiLF';
IR.MS2.MS2B_standard_sample_volume_ml = 10;
IR.MS2.MS2B_standard_sample_mass_g = 10;
IR.MS2.MS2B_HF_LF_cross_calibration_percent = 0.05;
IR.MS2.MS2B_HF_adjustment_range_percent = 0.13;
IR.MS2.source = 'Bartington MS2 Operation Manual OM0408/49, section 6; frequencies and field: Bartington brochure DS0020';

IR.VFTB.name = 'MAG Instruments Variable Field Translation Balance (electromagnet version)';
IR.VFTB.dynamic_range_Am2_electromagnet = [1e-8 0.1];
IR.VFTB.noise_Am2_electromagnet = 1e-8;
IR.VFTB.field_mT_max_electromagnet = 1000;
IR.VFTB.field_mT_LAMP_at_30A = 983;                   % LAMP field calibration, October 2025
IR.VFTB.temperature_C_min_electromagnet = -180;       % with liquid nitrogen
IR.VFTB.temperature_ramp_C_per_min_max = 60;          % highest advisable
IR.VFTB.temperature_C_max_electromagnet = 800;
IR.VFTB.sample_diameter_mm_electromagnet = 5;
IR.VFTB.sample_length_mm_electromagnet = 9;
IR.VFTB.FORC_capable = true;
IR.VFTB.FORC_parameters = {'Maximum field','dH Inside','dH Outside','Saturation field'};
IR.VFTB.output_formats_note = 'manual describes parameter .txt, data .txt, .pdf, .jpg; FORC files are FORCinel-compatible.';
IR.VFTB.source = 'MAG Instruments VFTB User Manual v3, sections 1.1-1.5 and 4.5.3-4.5.9';

IR.JR6.name = 'AGICO JR-6 dual-speed spinner magnetometer';
IR.JR6.sensitivity_lowSpeed_Aperm = 12e-6;            % AGICO manual v3.1 (June 2018), low speed
IR.JR6.sensitivity_Aperm = 2.4e-6;                    % AGICO manual v3.2 (Sep 2022)
IR.JR6.measurement_range_Aperm_max = 12500;           % AGICO manual v3.2 (Sep 2022)
IR.JR6.measurement_accuracy_percent = 1;              % AGICO manual v3.2 (Sep 2022)
IR.JR6.measurement_accuracy_Aperm_offset = 2.4e-6;    % AGICO manual v3.2 (Sep 2022)
IR.JR6.spin_speed_rps_high = 87.7;                    % AGICO manual v3.2 (Sep 2022)
IR.JR6.spin_speed_rps_low = 16.7;                     % AGICO manual v3.2 (Sep 2022)
IR.JR6.specimen_cylinder_diameter_mm = 25.4;
IR.JR6.specimen_cylinder_height_mm = 22.0;
IR.JR6.specimen_cube_mm = [20 22.7 23.5];             % supported cube sizes
IR.JR6.source = 'AGICO JR-6A/JR-6 Spinner Magnetometer User Manual v3.2, September 2022. https://agico.cz/downloads/documents/manuals/jr6-man.pdf';
IR.JR6.notes = 'Used for remanence vector/intensity after NRM, AF, thermal, ARM, IRM and Lowrie steps. The JR-6 is repositioned by hand (2, 4 or 6 positions); only the JR-6A does it automatically.';

IR.TD48.name = 'ASC Scientific TD-48 SC thermal demagnetizer';
IR.TD48.temperature_C_min = 20;                       % unheated step; the oven range starts at 25
IR.TD48.temperature_C_max_nominal = 700;              % LAMP protocol practical maximum
IR.TD48.temperature_C_max_manufacturer = 800;         % ASC website upper end
IR.TD48.temperature_accuracy_C = 10;                  % ASC website
IR.TD48.temperature_repeatability_C = 1;              % ASC website
IR.TD48.specimen_capacity = 48;                       % ASC website, TD-48SC single-chamber
IR.TD48.oven_residual_field_nT_max = 10;              % ASC website, TD-48SC oriented E-W (another table there: 50)
IR.TD48.specimen_size_note = 'One-inch diameter or one-inch cubic geologic samples (ASC website).';
IR.TD48.options_at_LAMP = {'controlled field coil','controlled atmosphere chamber'};
IR.TD48.source = 'ASC Scientific TD-48SC/TD-48 Thermal Demagnetizer web page. https://www.ascscientific.com/products/asc-model-td48-thermal-demagnetizer';
IR.TD48.notes = 'Stepwise thermal demagnetization; remanence-altering and potentially alteration-prone. LAMP practical maximum 700 deg C; manufacturer maximum 800 deg C.';

IR.IM1030.name = 'ASC Scientific IM-10-30 impulse magnetizer';
IR.IM1030.pulse_mT_min = 3;                           % coil #1
IR.IM1030.pulse_mT_max = 2700;                        % coil #3, one-inch cores
IR.IM1030.pulse_T_max_nominal = 2.7;
IR.IM1030.pulse_T_max_manufacturer = 2.8;             % ASC website: more than 28 kG for full-size specimens
IR.IM1030.pulse_T_max_small_specimens = 5.0;          % ASC website: coil #4, vials of 7/16 x 3/4 inch
IR.IM1030.coil_cavity_diameter_inch = [2.00 2.00 1.25 0.50];   % coils #1 to #4
IR.IM1030.coil_field_mT_min = [3 30 150 300];
IR.IM1030.coil_field_mT_max = [60 1100 2700 5000];
IR.IM1030.source = 'ASC Scientific IM-10-30 Impulse Magnetizer web page. https://ascscientific.com/products/asc-impulse-magnetizers';
IR.IM1030.notes = 'Practical maximum for IRM/SIRM/Lowrie in the LAMP plan; true saturation may not be achieved for goethite and some hematite-rich samples. One-inch cores and 7 cc boxes reach 2.7 T in coil #3; 5 T is only for vials of 11 mm in coil #4.';
end

function txt = rightPanelText(topic)
switch topic
    case 'grain'
        txt = {
            'GRAIN-SIZE DISTRIBUTION AND DOMAIN PROBABILITY'
            '================================================'
            ''
            'Share of mass vs share of signal (table below)'
            '- Mass %: each mineral''s share of the magnetic minerals (rows 1-7 of the table, by mass).'
            '- chi %, Ms %, SIRM %: its share of the susceptibility (MS2 LF), saturation magnetization and SIRM of the magnetic fraction.'
            '- Matrix row: share of the whole sample (mass) and of the bulk chi; blank when the concentration is Unknown.'
            '- Remanence-based experiments see the signal shares. Magnetite (Ms ~92 Am2/kg) outweighs hematite (~0.5 Am2/kg) by'
            '  about 200 in Ms, so a few % of magnetite by mass usually dominates chi, Ms and SIRM.'
            ''
            'What this tab represents'
            '- Visualization of the grain-size assumptions used by Domains from size.'
            '- The top plot can show weighted distributions, individually normalized distributions, both views, or a stacked weighted view.'
            '- Weighted curves use the effective normalized mineral percentage; individually normalized curves are only for visibility.'
            '- The lower plot shows soft domain-probability curves for one selected mineral.'
            ''
            'Distribution model'
            '- The model uses a lognormal distribution because grain sizes are positive and commonly right-skewed.'
            '- The size in the mixture table is treated as the median grain size.'
            '- Size spread (%) is the coefficient of variation: standard deviation / mean x 100.'
            '- Each mineral PDF is area-normalized, multiplied by its effective mixture fraction, and then summed to form the composite distribution.'
            '- Exports retain the weighted per-nm density values.'
            '- For plotting on the logarithmic x-axis, the app displays log-size density p(log10 d)=p(d)*d*ln(10), which makes visual area more intuitive.'
            '- In weighted mode, distribution area reflects mineral abundance; peak height also depends strongly on spread.'
            '- The app reports the corresponding lognormal mean and standard deviation in the results and exports.'
            ''
            'Domain-boundary model'
            '- Domain thresholds are treated as approximate transition zones, not hard limits.'
            '- Soft logistic boundaries are used around mineral-specific reference sizes.'
            '- Boundary spread controls how gradual those transitions look; range 5-100%, default 20%.'
            '- Reference boundary lines are visual guides only; they are not automatic measurements.'
            ''
            'Caveats'
            '- Domain state also depends on shape, oxidation, composition, stress, interactions, and temperature.'
            '- Shape enters through the demagnetizing-factor difference of the ellipsoid chosen with ShapeID. The soft domain limits are assumptions.'
            '- Derivative curves (IRM GAP, AF and thermal spectra, chi(T), M(T)) use cubic-spline resampling and Gaussian smoothing.'
            '- These probabilities are first-guess planning/teaching outputs, not measured grain-size or domain fractions.'
            ''
            'Where the size distribution is used downstream'
            '- Grain size sets coercivity in Tabs 4-7, 11 and 12.'
            '- Thermal unblocking (Tabs 8 and 11) uses the whole lognormal distribution. Each domain column takes'
            '  the part of the distribution inside its soft size window, and every size gets its own blocking temperature'
            '  (Neel 1949; Pullaiah et al. 1975). Widening Size spread therefore broadens the unblocking spectrum.'
            '- The same component size distributions set coercivity (Tabs 4-7, 11, 12). If the table assigns more to a'
            '  domain than the size distribution can supply (e.g. 10 % MD in an 80 nm row), the remainder takes sizes typical of that'
            '  domain (~10 um for magnetite MD) instead of the edge of the size distribution.'
            };
    case 'chi'
        txt = {
            'BULK AND FREQUENCY-DEPENDENT SUSCEPTIBILITY'
            '================================================'
            ''
            'What this tab represents'
            '- Bartington MS2B dual-frequency susceptibility at 465 and 4650 Hz.'
            '- KLY-5 low-field susceptibility at 1220 Hz as an intermediate-frequency check between MS2B LF and HF.'
            '- Component separation into SP, stable ferrimagnetic, paramagnetic and diamagnetic terms.'
            '- The relative susceptibility at MS2 LF, KLY-5 and MS2 HF is labeled on the plot; component values are in the results box.'
            ''
            'Key equations'
            '- Volume susceptibility: M = chi * H.'
            '- Mass susceptibility: chi_m = chi / density, in m^3/kg.'
            '- chi_fd% = 100 * (chi_LF - chi_HF) / chi_LF.'
            '- LF-to-KLY and KLY-to-HF susceptibility drops are also reported, normalized to a 10x frequency interval. Here, `per 10x f` means per factor-of-ten change in frequency, not 10 Hz.'
            '- SP dispersion: each SP grain size d contributes a Debye term with a blocked floor,'
            '    chi(f,d) = chi0 * [ r + (1 - r) / (1 + (2*pi*f*tau)^2) ],   r = kB*T/(K*V) = 1/ln(tau/tau0)'
            '  (Neel 1949; Egli 2009), averaged over the SP component''s own size distribution.'
            '- tau = tau0*exp(K V/kB T) grows very steeply with size, so only a narrow band of sizes (about 18-25 nm for'
            '  magnetite) gives frequency dependence between 465 and 4650 Hz.'
            '- Model chi_fd% for an all-SP magnetite row: about 10 % at 20-22 nm with a 35 % size spread (natural soils'
            '  rarely exceed 10-14 %); narrower spreads give higher values (about 24 % at 15 %), above natural maxima.'
            '- Hematite can carry an SP column (SP/SD threshold 27.5 nm, Jiang et al. 2014); SP hematite gives a'
            '  few % chi_fd but contributes far less chi than SP magnetite.'
            '- Goethite can carry SP grains too (below ~59 nm equivalent size). Most of its susceptibility is'
            '  antiferromagnetic and does not relax, so SP goethite gives chi_fd of only ~1 %.'
            ''
            'Main assumptions'
            '- SP grains near the blocking boundary contribute strongly to LF susceptibility but less to HF susceptibility.'
            '- Stable SD, PSD, MD and Hard grains are frequency-independent over the MS2 range (Dearing et al. 1996).'
            '  A mixture without SP grains therefore gives chi_fd = 0 %.'
            '- Paramagnetic and diamagnetic components dilute chi_fd% and can hide SP signals in clay-rich sediments.'
            '- Values are relative unless calibrated against measured mass/volume standards.'
            ''
            'Important parameters'
            '- mineral %: contribution of each mineral to the bulk sample.'
            '- size nm: controls the SP relaxation time.'
            '- SP/SD/PSD/MD/Hard/Para/Dia %: component fractions within each row.'
            '- ShapeID and anisotropy controls weakly scale ferrimagnetic susceptibility.'
            ''
            'LAMP equipment'
            '- Bartington MS2B: 465 Hz and 4650 Hz, standard 10 cm^3 pots, rapid screening.'
            '- AGICO KLY-5: 1220 Hz, high sensitivity, useful for weak samples and AMS/temperature protocols.'
            ''
            'Interpretation guide'
            '- chi_fd < 2%: little near-SP contribution or strong dilution.'
            '- chi_fd 2-10%: mixed SP and stable grains.'
            '- chi_fd > 8-10%: abundant near-SP grains, commonly pedogenic/authigenic fine ferrimagnetic material.'
            '- The three-frequency pattern improves relaxation interpretation, but mineral identity is non-unique without IRM/ARM/hysteresis/thermal checks.'
            ''
            'Calibration'
            '- Each component contributes volume fraction x kappa (SI): magnetite 3.1 (SD-MD, Heider et al. 1996) and 5.2 for SP'
            '  (Dearing 1999); hematite 3.2e-3; paramagnetic silicate 4.3e-4; quartz/calcite -1.4e-5.'
            '- The results box gives the absolute LF value (kappa SI and chi m3/kg) for the composition in the table.'
            };
    case 'chiH'
        txt = {
            'FIELD-DEPENDENT SUSCEPTIBILITY chi(H)'
            '====================================='
            ''
            'What this tab represents'
            '- AGICO KLY-5 susceptibility measured as a function of the AC field amplitude, 5 to 750 A/m (LAMP range).'
            '- In this low-field range susceptibility is constant for'
            '  para/dia minerals, SD grains and pure magnetite, INCREASES with field for grains with domain walls'
            '  (Rayleigh law), and can decrease slightly for SP grains near the blocking size (Langevin).'
            ''
            'Key equations'
            '- Rayleigh law (wall-bearing PSD/MD grains, coarse hematite): M = chi_i*H + eta*H^2, so chi = chi_i + eta*H.'
            '  Model: chi = chi_i*(1 + beta*Heff), Heff = 600*tanh((sqrt(H^2+30^2)-30)/600) A/m: flat below ~10-100 A/m'
            '  (Jackson et al. 1998), tapered above ~600 A/m (teaching assumption).'
            '- Field-dependence parameter (Hrouda et al. 2006; Clark 2016):  kHd = [k(300 A/m) - k(30 A/m)] / k(300 A/m).'
            '  beta is calibrated so each component reproduces its literature kHd:'
            '    magnetite, maghemite, greigite MD 0.5 % (< 1 %) | titanomagnetite MD: linear, 0.5 % (TM0) to 20 % (TM60)'
            '    pyrrhotite 4 % at 30 um rising to 45 % at 250 um | hematite 0 below 15 um (SD) to 65 % for mm crystals'
            '    PSD = half of MD (assumption); SD, SP (Rayleigh part), goethite, para and dia: 0.'
            '- SP grains: chord susceptibility M/H = chi0 * 3L(x)/x, L(x) = coth(x) - 1/x, x = mu0*Ms*V*H/(kB*T),'
            '  averaged over the SP size distribution. Only grains near the SP/SD size (~20-25 nm magnetite) are affected.'
            ''
            'How to read the results'
            '- kHd < 1 %: field-independent (magnetite, SD grains, para/dia) - chi and AMS do not depend on the bridge field.'
            '- kHd 1-5 %: weak Rayleigh increase; 5-20 %: Ti-rich titanomagnetite or pyrrhotite; > 20 %: coarse pyrrhotite or MD hematite.'
            '- kHd < 0: SP grains near the blocking size.'
            '- Strong field dependence means AMS and chi measured at different bridge fields are not comparable.'
            ''
            'Main assumptions'
            '- Literature kHd values come from dilute rocks (self-demagnetization N = 1/3; Clark 2016); concentrated samples show less.'
            '- The Rayleigh coefficient depends on stress, oxidation and Ti content; values are representative, not universal.'
            '- The out-of-phase (quadrature) part of chi is not modeled.'
            ''
            'LAMP equipment'
            '- AGICO KLY-5 Kappabridge (field amplitude 5-750 A/m).'
            '- Use this test when titanomagnetite or pyrrhotite are suspected, or before comparing AMS measured at different fields.'
            ''
            'References'
            '- Clark, D.A. (2016). ASEG Extended Abstracts 2016, 1-9. doi:10.1071/ASEG2016ab233'
            '- Hrouda, F., Chlupacova, M., & Mrazova, S. (2006). Phys. Earth Planet. Inter., 154, 323-336. doi:10.1016/j.pepi.2005.09.013'
            '- Jackson, M., Moskowitz, B., Rosenbaum, J., & Kissel, C. (1998). Earth Planet. Sci. Lett., 157, 129-139. doi:10.1016/S0012-821X(98)00032-6'
            };
    case 'ams'
        txt = {
            'ANISOTROPY OF MAGNETIC SUSCEPTIBILITY (AMS)'
            '================================================'
            ''
            'What this tab represents'
            '- KLY-5 AMS-style tensor behavior summarized by angular response and principal susceptibilities.'
            '- The synthetic fabric combines mineral shape, component susceptibility and sample-scale fabric controls.'
            ''
            'Key equations'
            '- Susceptibility tensor principal values: K1 >= K2 >= K3.'
            '- Lineation: L = K1 / K2.'
            '- Foliation: F = K2 / K3.'
            '- Corrected anisotropy degree, Jelinek Pj:'
            '    Pj = exp(sqrt(2 * sum((ln Ki - mean(ln K))^2))).'
            '- Shape parameter:'
            '    T = (2*ln(K2) - ln(K1) - ln(K3)) / (ln(K1) - ln(K3)).'
            '- T < 0 is prolate/lineation dominated; T > 0 is oblate/foliation dominated.'
            ''
            'Domain-weighted tensor model'
            '- Bulk tensor = sum over every mineral x domain component of (fraction x kappa) x its own fabric tensor.'
            '- Grain-scale anisotropy (long a, intermediate b, short c axes of the grain):'
            '  MD/PSD ferrimagnets  k_i = 1/(N_i + 1/kappa_int): maximum along the long axis (NORMAL fabric);'
            '  SD (and elongated Hard) ferrimagnets: blocked moments hardly respond along the easy (long) axis, so the'
            '    maximum is perpendicular to it: INVERSE fabric (Ferre 2002). Strength u = dN/(dN + 0.1) from ShapeID;'
            '  SP grains: maximum along the easy axis (normal);'
            '  hematite and pyrrhotite: basal-plane anisotropy, minimum along the c-axis (k3 = c; normal oblate);'
            '  paramagnetic silicates (phyllosilicates): oblate, P = 1.3, minimum along c (Martin-Hernandez & Hirt 2003);'
            '  quartz/calcite, goethite and induced (Para) parts: isotropic.'
            '- Grains align with degree D = Anisotropy strength: Lineation (long axes along X), Foliation (short axes'
            '  along Z) or Mixed (both).'
            '- Fabric types: normal (K1 along X / K3 along Z), inverse (swapped), intermediate (partial swap).'
            '  About 20 % SD contribution can already give intermediate fabrics (Ferre 2002).'
            '- Results list each subfabric''s share of chi and its own Pj (export AMSSubfabrics).'
            ''
            'Main assumptions'
            '- Non-interacting grains (no distribution anisotropy); all minerals share one alignment degree D.'
            '- The model does not simulate measurement positions, holder correction, tensor uncertainty or eigenvector scatter.'
            '- Paramagnetic fabrics can dominate AMS in weakly magnetic clay-rich sediments.'
            ''
            'Important parameters'
            '- Anisotropy strength (%): sample-scale fabric amplitude. It changes susceptibility and AMS, not Ms or remanence.'
            '- Field/easy-axis angle: orientation of K1 relative to the modeled applied field.'
            '- Fabric style: mixed, lineation-dominated or foliation-dominated.'
            ''
            'LAMP equipment'
            '- AGICO KLY-5 with AMS rotator/sample protocol.'
            '- Outputs to compare with real data: K1, K2, K3, Pj, T, L, F and eigenvectors.'
            ''
            'References'
            '- Ferre, E.C. (2002). Geophys. Res. Lett., 29(7), 1127. doi:10.1029/2001GL014367'
            '- Martin-Hernandez, F., & Hirt, A.M. (2003). Tectonophysics, 367, 13-28. doi:10.1016/S0040-1951(03)00127-6'
            '- Jelinek, V. (1981). Tectonophysics, 79, T63-T67. doi:10.1016/0040-1951(81)90110-4'
            };
    case 'hysteresis'
        txt = {
            'HYSTERESIS LOOP AND DAY-PLOT PROXY'
            '==================================='
            ''
            'What this tab represents'
            '- VFTB room-temperature M-H loop plus a Day-style point.'
            '- Loop, Mrs, Hc and Hcr all come from ONE switching-field distribution per component, the same'
            '  cumulative log-Gaussian used by Tabs 5, 7 and 11. Hcr is the DC demagnetization (backfield) of exactly the'
            '  components that build the loop, after the same maximum field.'
            ''
            'The four parameters in plain words'
            '- Ms (saturation magnetization, Am2/kg): magnetization when every grain is aligned. Tells how much magnetic mineral'
            '  there is, and which one (magnetite ~92, hematite ~0.5).'
            '- Mrs (saturation remanence, Am2/kg): what is left when the field returns to zero. The part that is "remembered".'
            '- Hc (coercivity, mT): reverse field at which M = 0 while the field is ON. Part of that zero is only a temporary tilt'
            '  of the moments, which springs back when the field is removed.'
            '- Hcr (coercivity of remanence, mT): reverse field that leaves zero remanence once it is switched OFF (backfield curve).'
            '  It counts only grains that truly flipped, so Hcr >= Hc.'
            '- Mrs/Ms and Hcr/Hc do not depend on the amount of mineral, only on the kind of grains. Fine (SD) magnetite: high Mrs/Ms'
            '  (~0.5), Hcr/Hc near 1. Coarse (MD) magnetite: Mrs/Ms of a few percent, Hcr/Hc of 4 or more.'
            '- New to this? Read Help > Concepts, then do the exercise in Help > Quick guide. Printable version: docs/HYSTERESIS_PRIMER.md.'
            ''
            'Before you interpret a measured loop'
            '- Still rising at 1 T (hematite, goethite)? Ms, Mrs and Hc are underestimated and the Day plot does not apply.'
            '- Subtract the high-field slope (clays, quartz, calcite) before reading Ms.'
            '- Hc from a 1 T loop and Hcr from a 2.7 T backfield are not strictly comparable for hard minerals.'
            '- Look at trends down-core, not at single points. Report maximum field, slope correction and sample mass.'
            ''
            'Reading the plots'
            '- Gray loop: as measured, including the para/dia high-field slope. Black loop: after slope correction.'
            '  Ms (dotted line), Mrs (orange dots at B = 0) and Hc (blue squares at M = 0) are read on the black loop,'
            '  as after VFTB slope correction. For dilute sediments the slope can dominate the raw loop.'
            '- Day plot limits (drop-down): Day et al. (1977), as reported by Roberts et al. (2018):'
            '  SD/PSD at Mrs/Ms 0.5 and Hcr/Hc 1.5; PSD/MD at 0.1 and 4. Dunlop (2002), magnetite: 0.5 and 2; 0.02 and 5.'
            '- Red dot: model (slope-corrected). Hollow red: model without slope correction (shown when para/dia > 5 % of M).'
            '  Blue diamond: measured values typed into the model vs measured table.'
            '- The Day region in the results box is a teaching proxy: SD+MD mixtures plot in the PSD field without PSD grains,'
            '  SP grains lower Mrs/Ms and raise Hcr/Hc, and the fields were defined for magnetite (Roberts et al. 2018).'
            ''
            'Self-consistent loop model'
            '- Each component i (mineral x domain) has Ms_i (intrinsic to the mineral), a remanent fraction Mrs_i = Ms_i * MrsMs(d)'
            '  and a switching-field distribution F_i(B) = CLG(Bhalf_i, DP_i).'
            '- Descending branch from +Bmax:  M(B) = sum Mrs_i*[F_i(Bmax) - 2 F_i(|B|)] (B<0; = sum Mrs_i*F_i(Bmax) for B>=0)'
            '                                        + sum (Ms_i - Mrs_i)*tanh(B / Brev_i).   Ascending: M_asc(B) = -M_desc(-B).'
            '- Backfield of the same components: M_r(B) = sum Mrs_i*[F_i(Bmax) - 2 F_i(B)];  Hcr is where M_r = 0.'
            '- Mrs/Ms per domain (Dunlop 2021 Table 1): SD 0.50, PSD 0.18, MD 0.02; hematite 0.60 (Ozdemir & Dunlop 2014).'
            '  SP column: 0.50 x the fraction of its grains blocked at room temperature.'
            '- Reversible part: (Ms_i - Mrs_i)*tanh(B/Brev_i) with Brev_i = mu0*Ms*(1-Mrs/Ms)/kappa_i, so the initial slope is the calibrated kappa.'
            '- Resulting pure magnetite points: SD 80 nm Hcr/Hc 1.20, Mrs/Ms 0.50; PSD 0.4 um 1.73, 0.18; MD 5 um 4.35, 0.02. SD sits just above the'
            '  Stoner-Wohlfarth 1.09 because the switching fields are distributed. SD+MD mixtures follow a Dunlop-type mixing trend.'
            '- Hard phases not saturated by the ~1 T loop (e.g. hematite) contribute only the fraction F_i(Bmax); then the loop Hcr'
            '  differs from the Tab 5 Hcr (backfield after the 2.7 T IM-10-30 pulse). Both values are reported.'
            ''
            'Main assumptions'
            '- No particle interactions, no thermal relaxation in the loop, reversible part as tanh (Fabian & von Dobeneck 1997 decomposition).'
            '- Slope correction subtracts the modeled para/dia component exactly; a measured correction fits a line at high field and'
            '  also removes any unsaturated hard-phase slope (hematite, goethite), so measured Ms can be slightly lower.'
            '- Mixtures can occupy PSD-like Day-plot regions even when they are not true PSD grains.'
            ''
            'Important parameters'
            '- Hard fraction and mineral Bhalf values control high-coercivity behavior.'
            '- ShapeID increases coercivity-like scaling.'
            '- Para/Dia fractions add linear high-field slope.'
            '- Grain size: coercivity follows a continuous size law on each component''s effective size: highest for SD, lower for PSD and MD, plateau below the SD reference size (Dunlop 2021; Egli 2004).'
            '- Absolute values: the results box gives Ms and Mrs in Am2/kg for the composition in the table.'
            ''
            'LAMP equipment'
            '- MAG Instruments VFTB for M-H loops and high-field slope behavior.'
            '- ASC IM-10-30 for SIRM preparation before backfield procedures.'
            '- Day-plot interpretation should be combined with IRM, ARM, chi_fd and demag spectra.'
            ''
            'References'
            '- Stoner, E.C., & Wohlfarth, E.P. (1948). Phil. Trans. R. Soc. A, 240, 599-642. doi:10.1098/rsta.1948.0007'
            '- Wohlfarth, E.P. (1958). J. Appl. Phys., 29, 595-596. doi:10.1063/1.1723232'
            '- Fabian, K., & von Dobeneck, T. (1997). J. Geophys. Res., 102(B8), 17659-17677. doi:10.1029/97JB01051'
            '- Dunlop, D.J. (2021). Geophys. J. Int., 225(1), 1-14. doi:10.1093/gji/ggaa569'
            '- Ozdemir, O., & Dunlop, D.J. (2014). J. Geophys. Res. Solid Earth, 119, 2582-2594. doi:10.1002/2013JB010739'
            '- Day, R., Fuller, M., & Schmidt, V.A. (1977). Phys. Earth Planet. Inter., 13, 260-267. doi:10.1016/0031-9201(77)90108-X'
            '- Dunlop, D.J. (2002). J. Geophys. Res., 107(B3), 2056. doi:10.1029/2001JB000486'
            '- Roberts, A.P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). J. Geophys. Res. Solid Earth, 123, 2618-2644. doi:10.1002/2017JB015247'
            };
    case 'irm'
        txt = {
            'IRM ACQUISITION, BACKFIELD AND GAP'
            '==================================='
            ''
            'What this tab represents'
            '- IM-10-30 stepped IRM acquisition with JR-6 or VFTB remanence measurement.'
            '- Backfield demagnetization after SIRM.'
            '- GAP derivative for coercivity-component visualization.'
            '- The plot overlays the smoothed acquisition curve and marks the GAP peak and its 50% slope bounds.'
            ''
            'Key equations'
            '- Each coercivity population is modeled as a cumulative log-Gaussian:'
            '    IRM_i(B) = SIRM_i * Phi((log10(B) - log10(B1/2_i)) / DP_i).'
            '- GAP(B) = dIRM / dlog10(B).'
            '- S-ratio = -IRM(-300 mT) / SIRM.'
            '- HIRM = 0.5 * (SIRM + IRM(-300 mT)), with IRM(-300 mT) signed (negative for soft remanence); reported as HIRM/SIRM (Roberts et al. 2020).'
            '- Hcr is the negative field where backfield remanence crosses zero.'
            ''
            'Main assumptions'
            '- Component peaks are prescribed by mineral and domain/component settings.'
            '- This is not a fitted unmixing inversion; it is a forward simulator.'
            '- Goethite and some hematite may not be fully saturated at 2.7 T.'
            ''
            'Important parameters'
            '- Bhalf: median acquisition field.'
            '- DP: dispersion parameter in log10 field.'
            '- Hard %: high-coercivity hematite/goethite-like contribution.'
            '- IRM and backfield step lists can be edited at the top of this tab.'
            ''
            'Backfield, S-ratio and HIRM'
            '- The backfield starts from the IRM actually reached at the strongest pulse:'
            '    IRM_back(B)/SIRM = sum amp_i*[F_i(Bsat) - 2 F_i(|B|)] / sum amp_i*F_i(Bsat).'
            '  Full saturation is not assumed, so hematite also gives an Hcr.'
            '- S-ratio = -IRM(-300 mT)/SIRM; HIRM = (SIRM + IRM(-300 mT))/2, reported as HIRM/SIRM (Roberts et al. 2020).'
            '  HIRM/SIRM is ~0 for magnetite and ~1 for hematite.'
            '- The same CLG distributions build the Tab 4 hysteresis loop, so the Tab 4 and Tab 5 Hcr agree unless a hard phase is'
            '  not saturated by the 1 T loop field.'
            '- Component Bhalf: magnetite SD 50 mT, PSD ~30, MD ~10-16, SP ~17.5; hematite 400 mT; goethite 4 T. The results box gives absolute SIRM and HIRM.'
            ''
            'LAMP equipment'
            '- ASC IM-10-30: pulses from 3 mT (coil #1) to 2.7 T (coil #3) for one-inch cores.'
            '- AGICO JR-6: remanence after each IRM/backfield step.'
            '- VFTB can be used for automated in-field/backfield-style curves where suitable.'
            ''
            'References'
            '- Kruiver, Dekkers & Heslop (2001) EPSL 189, 269-276, doi:10.1016/S0012-821X(01)00367-3 (CLG components).'
            '- Roberts et al. (2020) Geoscience Letters 7, 8, doi:10.1186/s40562-020-00157-5 (S-ratio and HIRM definitions).'
            ''
            'Smoothing control'
            '- The Gaussian half-width applied to the GAP derivative is set by the "Smoothing (pts)" field on the shared left panel; default 15. Lower values reveal narrower peaks but can amplify spline overshoot; higher values merge nearby coercivity components.'
            };
    case 'arm'
        txt = {
            'ARM, chi_ARM AND pARM'
            '====================='
            ''
            'What this tab represents'
            '- LDA5/PAM1 ARM acquisition in a decaying AF plus small DC bias field.'
            '- pARM approximates coercivity-window acquisition.'
            '- The lower plot shows modeled ARM carrier contribution by SP/viscous, SD, PSD, MD and Hard classes.'
            '- These carrier percentages are also in the results box and export tables.'
            ''
            'Key equations'
            '- ARM is proportional to the DC bias field for weak bias:'
            '    chi_ARM = ARM / H_bias.'
            '- chi_ARM / chi_lf and ARM / SIRM are grain-size/domain-state proxies reported in the results box.'
            '- SD and small PSD ferrimagnetic grains acquire ARM efficiently; MD and Hard components are less efficient.'
            '- Carrier percentages are normalized modeled contributions, not measured abundance fractions.'
            ''
            'Main assumptions'
            '- ARM efficiency peaks for SD-like grains and decreases for MD grains.'
            '- SP grains have weak or unstable remanence and low ARM efficiency.'
            '- pARM windows are approximated from the AF step sequence, not measured as separate laboratory windows.'
            ''
            'Important parameters'
            '- ARM bias (uT): DC field applied during ARM acquisition.'
            '- ARM AF peak (mT): peak alternating field.'
            '- ARM/pARM AF step list can be edited at the top of this tab.'
            '- SD/PSD fractions and ShapeID strongly affect ARM intensity.'
            '- Coercivity depends on grain size: fine SD magnetite acquires and keeps ARM to higher AF peaks than coarser magnetite (King et al. 1982; Kruiver & Passier 2001).'
            ''
            'LAMP equipment'
            '- AGICO LDA5 with the PAM1 unit, which gives the bias field for ARM and pARM. LAMP plans to acquire the PAM1.'
            '- AGICO JR-6 for remanence measurement.'
            '- Typical bias fields: 50 or 100 uT; typical AF peak: 100 mT.'
            ''
            'Shared coercivity distributions'
            '- The IRM (Tab 5), AF (Tab 7), Lowrie (Tab 11), the hysteresis loop (Tab 4) and ARM all use the same'
            '  per-component coercivity distribution, so grain size or shape changes move them consistently.'
            '- ARM acquired up to an AF peak B follows F_i(B) of that distribution.'
            ''
            'Absolute ARM and its ratios'
            '- ARM = (chiARM/SIRM) x SIRM x H_bias for each component; H_bias = B_bias/mu0 (50 uT = 39.8 A/m).'
            '- chiARM/SIRM used (10^-3 m/A): SD 2; blocked SP 1.3; PSD 0.4 (assumption); MD 0.1; hematite, goethite 0.1 (assumption).'
            '- Reading it: > 1 x10^-3 m/A = well-dispersed SD grains (e.g. magnetofossils, up to ~5); < 0.2 x10^-3 = coarse'
            '  primary grains (Bishop & Egli 2011; Zhang et al. 2022); soils and loess with fine pedogenic grains ~1.3.'
            '- chiARM/chi falls when SP grains or para/dia minerals add chi without adding ARM.'
            '- Real SD samples are often lower because interacting grains (clumps, chains collapse) acquire less ARM.'
            ''
            'References'
            '- Bishop, S., & Egli, R. (2011). Icarus, 212(2), 960-962. arXiv:1010.5109'
            '- Egli, R. (2004). Stud. Geophys. Geod., 48, 391-446. doi:10.1023/B:SGEG.0000020839.45304.6d'
            '- Zhang, Q., et al. (2022). J. Geophys. Res. Solid Earth. doi:10.1029/2022JB024432'
            };
    case 'af'
        txt = {
            'AF DEMAGNETIZATION'
            '==================='
            ''
            'What this tab represents'
            '- Progressive alternating-field demagnetization of NRM, IRM or ARM.'
            '- Scalar M/M0 decay and removal spectrum are shown as step-based and smoothed derivative views.'
            '- The top plot marks the M/M0 = 0.75 and 0.25 levels for quick removal-stage reference.'
            ''
            'Key equations'
            '- Survival of each remanence population is the *same* cumulative log-Gaussian (CLG) coercivity distribution used by IRM acquisition:'
            '    M(AF)/M0 = sum_i amp_i * (1 - F_i(AF)),'
            '    F_i(B) = 1/2 * (1 + erf((log10 B - log10 Bhalf_i)/(sqrt(2) DP_i))).'
            '- Bhalf_i and DP_i are identical to the IRM acquisition kernel (Tab 5), so the AF MDF and the IRM B1/2 shift together when a mineral''s Bhalf, DP or shape changes.'
            '- MDF is the median destructive field where M/M0 = 0.5.'
            '- Removal spectrum = -d(M/M0)/dAF.'
            '- The smoothed curve uses dense spline resampling plus Gaussian smoothing for visualization.'
            '- Removal spectrum = first derivative of the smoothed M/M0 curve with sign changed.'
            '- Peak intervals are defined from second-derivative zero crossings around each first-derivative maximum.'
            '- The main results box reports the percent of M0 removed over the main interval.'
            ''
            'Main assumptions'
            '- This tab models intensity only, not vector directions.'
            '- No Zijderveld diagram, PCA, MAD or ChRM fitting is done yet.'
            '- Gyroremanence and anisotropic AF response are not included.'
            '- Dense resampling and Gaussian smoothing are used only to visualize peaks and intervals.'
            '- The derivative spectrum does not add information beyond the entered AF steps; original step results are still exported.'
            ''
            'Important parameters'
            '- AF demag step list can be edited at the top of this tab.'
            '- The library values P(i).Bhalf and P(i).BhalfDomMult, the grain size and the shape set the median coercivity; the MDF follows it.'
            '- P(i).DPDom sets the log-field dispersion.'
            '- Hard components survive to higher AF fields.'
            '- Viscous/low-coercivity components are removed early.'
            '- Coercivity uses the same grain-size law as Tab 5: fine SD magnetite has a higher MDF than coarser magnetite.'
            ''
            'LAMP equipment'
            '- AGICO LDA5: AF up to 200 mT (150 mT with medium decay, 100 mT with slow decay).'
            '- AGICO JR-6: remanence vector/intensity after each step.'
            '- Zijderveld diagrams and principal component analysis are not included.'
            ''
            'Shared coercivity distributions'
            '- The distribution that sets the AF MDF also builds the Tab 4 hysteresis loop and its Hcr (Fabian &'
            '  von Dobeneck 1997 decomposition). A shift in MDF here appears as a matching shift of Hc and Hcr in Tab 4.'
            ''
            'Smoothing control'
            '- The removal-spectrum smoothing half-width is set by the "Smoothing (pts)" field on the shared left panel; default 15. Larger values are useful when the AF step grid is sparse; smaller values expose narrower coercivity components.'
            };
    case 'thermal'
        txt = {
            'THERMAL DEMAGNETIZATION'
            '========================'
            ''
            'What this tab represents'
            '- Progressive TD-48 thermal demagnetization of remanence.'
            '- M/M0 and an unblocking-temperature spectrum are displayed as step-based and spline+Gaussian derivative views.'
            '- The top plot marks the temperature and M/M0 of each first-derivative peak.'
            ''
            'Key equations'
            '- Surviving remanence is represented with a logistic unblocking function:'
            '    M(T) = M0 / (1 + exp((T - Tub_eff) / width)).'
            '- Unblocking spectrum = -d(M/M0)/dT.'
            '- A cubic spline is fit through the experimental M/M0 steps.'
            '- The spline is C2 continuous: both first and second derivatives are continuous across knots.'
            '- Unblocking spectrum is calculated from the analytic first derivative of the spline at the original step positions.'
            '- Red labels mark local maxima in the spline-derived unblocking spectrum.'
            ''
            'Thermal unblocking kernel'
            '- Every SP, SD, PSD and Hard grain has its own blocking temperature Tb, solved from Neel-Brown relaxation with an'
            '  anisotropy that weakens on heating (Pullaiah et al. 1975):'
            '    K(Tb) * V / (k_B * Tb) = ln(T_obs / tau0),   K(T) = K20 * [Ms(T)/Ms(20 C)]^n,   V = (pi/6) d^3'
            '  K20 = prop field Keff_kJm3; Ms(T) = Bloch-Weiss law with the per-mineral beta and Tub as ceiling;'
            '  n = 2 (shape anisotropy; magnetite family and sulfides) or 4 (hematite; goethite by analogy); tau0 = 1e-9 s.'
            '- Tb rises smoothly towards Tub as grains get coarser and never exceeds it, so no artificial cap is needed.'
            '- Each mineral/domain population is spread over its lognormal grain-size distribution (Size nm and Size spread on'
            '  the grain-size tab). The curve is the weighted fraction of grains with Tb above each step temperature.'
            '- MD grains do not follow single-domain theory; they keep a logistic unblocking centered on Tub.'
            '- T_obs is the time held at the step temperature ("Plateau hold (min)" at the top of this tab, default 50 min). A LONGER hold'
            '  LOWERS Tb. The effect is large for fine grains and small for coarse grains close to Tc, as in the Pullaiah nomogram.'
            '- LAMP TD-48 step: 15-25 min ramp, 45-60 min plateau, 10-15 min cooling. Converting the ramp to an equivalent'
            '  isothermal time (Berndt et al. 2021, eq. 3) gives about 1-40 s, depending on the step temperature; cooling adds'
            '  a similar or smaller amount. Ramp + cooling are therefore < ~1 min against a 45-60 min plateau (< 2.5%), which'
            '  changes ln(T_obs/tau0) by < 0.1%, so only the plateau is entered.'
            '- The same kernel and hold time are used by Tab 11 (Lowrie three-axis IRM).'
            ''
            'Normalization'
            '- M0 = modeled NRM at 20 C (JR-6 measurement time 100 s). Grains already unblocked at room temperature carry'
            '  no NRM and are excluded. A first step at 20 C is unheated, so M/M0 = 1 there. If the step list starts above'
            '  20 C, the first point is correctly below 1.'
            ''
            'Laboratory-to-geological equivalence'
            '- The same kernel evaluated with T_obs = 10^5 yr gives the natural-equivalent curve (exported as'
            '  ThermalDemagNaturalEquivalent) and the "T50 natural-equivalent" scalar in the results box.'
            '- Pullaiah ratio = ln(T_obs_geol/tau0)/ln(T_obs_lab/tau0) (~1.72 for a 50 min plateau vs 10^5 yr; 1.73 for 45 min, 1.71 for 60 min) is reported as the quantity'
            '  that sets how far apart the two curves are.'
            '- "Median Tb per carrier" lists, for each mineral, the median lab blocking temperature of the grains carrying NRM'
            '  and that mineral''s share of the NRM.'
            ''
            'Main assumptions'
            '- Tub reference is mineral-dependent and approximate.'
            '- Chemical alteration during heating is only represented crudely.'
            '- This tab is scalar; vector component analysis is not included.'
            '- Peak labels are spectrum maxima, not automatically interpreted mineral identifications.'
            ''
            'Diagnostic temperatures'
            '- Thermal demag step list can be edited at the top of this tab.'
            '- 300-350 deg C: pyrrhotite/greigite and some alteration features.'
            '- 580 deg C: magnetite Curie temperature.'
            '- 675 deg C: hematite Neel temperature / high-unblocking component.'
            ''
            'LAMP equipment'
            '- ASC TD-48 SC thermal demagnetizer.'
            '- AGICO JR-6 after each heating step.'
            ''
            'Smoothing control'
            '- The unblocking-spectrum smoothing half-width is set by the "Smoothing (pts)" field on the shared left panel; default 15. Increase for coarse temperature grids; decrease to separate closely-spaced Curie/Neel points (e.g. magnetite 580 C vs sulfide ~330 C in overlapping spectra).'
            ''
            'References'
            '- Neel, L. (1949). Theorie du trainage magnetique des ferromagnetiques en grains fins avec applications aux terres cuites. Annales de Geophysique, 5, 99-136.'
            '- Pullaiah, G., Irving, E., Buchan, K.L., & Dunlop, D.J. (1975). Magnetization changes caused by burial and uplift. Earth and Planetary Science Letters, 28, 133-143. doi:10.1016/0012-821X(75)90221-6'
            '- Kent, D.V., & Miller, J.D. (1987). Redbeds and thermoviscous magnetization theory. Geophysical Research Letters, 14(4), 327-330. doi:10.1029/GL014i004p00327'
            '- Dunlop, D.J., & Ozdemir, O. (1997). Rock Magnetism: Fundamentals and Frontiers. Cambridge University Press. doi:10.1017/CBO9780511612794'
            };
    case 'fullChiT'
        txt = {
            'FULL-RANGE KAPPABRIDGE chi(T)'
            '============================='
            ''
            'What this tab represents'
            '- A conceptual stitched Kappabridge susceptibility experiment from CS-L cryogenic temperatures to CS4 high temperatures.'
            '- In practice, CS-L and CS4 are separate attachments and runs; the model joins them at room temperature for teaching.'
            ''
            'Key equations and features'
            '- Low-T anomalies use smooth step functions for Verwey and Morin transitions.'
            '- High-T Curie/Neel behavior uses logistic drops and optional Hopkinson peaks.'
            '- Heating/cooling difference represents mineralogical alteration.'
            '- The lower plot shows smoothed derivatives for *both* the heating and the cooling curves. Heating peaks are labeled in black; cooling peaks are labeled in red with "(cool)" suffix so they are easy to distinguish. This is the primary diagnostic view for irreversibility: peaks that appear on cool-down but not on heating (or shifted in temperature) indicate new phases formed or transitions destroyed during heating.'
            '- Dense spline resampling and Gaussian smoothing are used on the derivative to expose peak positions robustly.'
            ''
            'Main assumptions'
            '- The CS-L and CS4 curves can be scaled together at room temperature.'
            '- Verwey transition near 120 K (-153 deg C) indicates magnetite when preserved.'
            '- Morin transition near 263 K (-10 deg C) indicates hematite when not suppressed.'
            '- Goethite dehydration and maghemite inversion are qualitative alteration terms.'
            ''
            'Reading the lower plot'
            '- Heating and cooling peaks that coincide in temperature -> reversible transition (e.g. stable magnetite Curie point).'
            '- Cool-down peak absent where heating had one -> transition destroyed by heating (e.g. maghemite -> hematite inversion, sulfide oxidation).'
            '- Cool-down peak shifted from the heating peak -> composition or grain-state modified during heating.'
            '- Cool-down peak with no heating counterpart -> new phase formed during heating (commonly magnetite from sulfide oxidation).'
            '- The results box reports both the mean heating-cooling chi difference and the mean derivative difference as quantitative alteration proxies.'
            ''
            'Important parameters'
            '- Goethite alteration checkbox controls the 280-350 deg C alteration effect.'
            '- Mineral Tc/Tub/transition amplitudes and per-mineral CoolGain are stored in mineralProperties(); CoolGain sets how strongly the cooling leg differs from the heating leg for each mineral.'
            ''
            'LAMP equipment'
            '- AGICO KLY-5 + CS-L: approximately -192 to 0 deg C.'
            '- AGICO KLY-5 + CS4: room temperature to about 700 deg C.'
            '- Use argon for oxidation-sensitive sulfide or reduced samples when appropriate.'
            ''
            'Smoothing control'
            '- Both heating and cooling derivatives use the "Smoothing (pts)" field on the shared left panel; default 15.'
            ''
            'Mixture-sensitive amplitude'
            '- The bulk heating derivative is normalized to peak 1 (as before), and its pre-normalization amplitude is reported in the results box as Peak_scale_rel. Compare this scalar across presets to see how strongly the mixture drives the transition.'
            '- The cooling derivative and the three mineral-group derivatives (dotted lines: magnetite-group, hard minerals, para+dia) are normalized by the *same* scale as the bulk-heat derivative. Their peak heights therefore reflect their contribution to the bulk transition, not their own maximum.'
            '- A "Cool/heat peak ratio" scalar in the results box quantifies reversibility: 1.0 means fully reversible (same peak height on cool); <1 means the transition weakened on cool (alteration); >1 means the cool derivative has a bigger peak than heating, usually indicating a new phase formed during the run.'
            '- Mineral-group curves (dotted) are derivatives, not raw chi.'
            };
    case 'mt'
        txt = {
            'VFTB M(T) THERMOMAGNETIC CURVES'
            '================================'
            ''
            'What this tab represents'
            '- Magnetization as a function of temperature in a constant DC field.'
            '- The low-temperature part, from -180 deg C, corresponds to the VFTB with liquid nitrogen.'
            ''
            'Key equations'
            '- Ferrimagnetic/weak-ferromagnetic magnetization decreases toward Tc:'
            '    Ms(T) proportional to (1 - T/Tc)^beta_i,'
            '  with a *per-mineral* exponent beta_i stored in P(i).beta_bloch.'
            '- Defaults: beta = 0.43 for magnetite, titanomagnetite, maghemite, greigite, pyrrhotite (value of magnetite, Dunlop & Ozdemir 1997; assumed for the others); beta = 0.50 for hematite and goethite (mean-field default near the Neel temperature; Dunlop & Ozdemir 1997 ch. 3).'
            '- Field response is scaled by a simple low-field Langevin-like factor.'
            '- Verwey transition of magnetite (120 K, -153 deg C): below it the magnetization in the field is lower, because the'
            '  low-temperature phase is harder to saturate. The drop is 7 % at 0.4 T (Ozdemir 2000) and larger in weaker fields:'
            '  the model uses 7 % x 0.4 T/B, with a maximum of 33 %. The 1/B rule is an assumption.'
            '- -dM/dT highlights Curie/Neel transitions; positive and negative extrema are marked after spline resampling and Gaussian smoothing.'
            ''
            'Main assumptions'
            '- The inducing field is spatially uniform and constant.'
            '- Heating/cooling hysteresis and alteration are simplified.'
            '- Magnetic moment is relative, not calibrated Am^2 or A/m.'
            '- Paramagnetic minerals are not included. In real clay-rich samples their magnetization grows as 1/T on cooling and can hide the Verwey step.'
            '- Below 20 deg C, Ms rises smoothly: 5.5 % in magnetite down to the Verwey transition (Ozdemir 2000); the same rule is assumed for the others.'
            ''
            'Important parameters'
            '- M(T) field (mT): inducing field used for the thermomagnetic run.'
            '- High-T steps: editable list or MATLAB-style range, e.g. 20:50:700 = minimum:step:maximum (20, 70, ..., 670; values are clipped/validated by the VFTB limits).'
            '- Tc/Tub values set transition positions.'
            '- P(i).beta_bloch controls how sharp the drop toward Tc is; visible in the exported MineralParameterLibrary.csv.'
            ''
            'LAMP equipment and visible limits'
            '- MAG Instruments VFTB, electromagnet version: up to 1000 mT (983 mT at 30 A in the LAMP calibration of October 2025).'
            '- Temperature: -180 deg C (liquid nitrogen) to 800 deg C. The highest advisable ramp is 60 deg C/min.'
            ''
            'Smoothing control'
            '- The -dM/dT smoothing half-width is set by the "Smoothing (pts)" field on the shared left panel; default 15. Increase when the temperature grid is coarse (e.g. 20:50:700); decrease when using dense steps to reveal narrow Curie peaks.'
            };
    case 'lowrie'
        txt = {
            'LOWRIE THREE-AXIS IRM'
            '====================='
            ''
            'What this tab represents'
            '- Lowrie-style coercivity and unblocking-temperature separation.'
            '- Three orthogonal IRMs are simulated: soft 100 mT, medium 400 mT and hard 2.7 T.'
            ''
            'Laboratory protocol'
            '- Impart hard component with 2.7 T along one axis using IM-10-30.'
            '- Impart medium component with 400 mT on a second axis.'
            '- Impart soft component with 100 mT on a third axis.'
            '- Thermally demagnetize with TD-48 and measure with JR-6 after each step.'
            '- Lowrie thermal steps can be edited as comma-separated values or MATLAB-style ranges such as 20:50:700 = minimum:step:maximum.'
            ''
            'Interpretation'
            '- Soft component unblocking below 580 deg C: magnetite/titanomagnetite.'
            '- Medium component loss around 300-350 deg C: pyrrhotite/greigite or alteration-sensitive phases.'
            '- Hard component surviving near/above 580 deg C: hematite-like high-coercivity/high-unblocking carriers; very hard low-T component can indicate goethite.'
            '- The lower plot summarizes initial axis fractions plus residual fractions at key reference temperatures.'
            '- These are shown as grouped bars for Initial, 300, 350, 580 and 675 deg C where available.'
            ''
            'Orthogonal-axis model'
            '- The three IRMs are simulated as vectors for randomly oriented uniaxial grains: each grain reverses only if'
            '  its moment points against the new field AND the field exceeds its Stoner-Wohlfarth switching field'
            '  Hk*h(psi), h = (cos^2/3 psi + sin^2/3 psi)^-3/2 (Stoner & Wohlfarth 1948).'
            '- Grains with easy axes nearly perpendicular to a later, weaker field are not reset by it and keep their'
            '  earlier component. So the medium and hard axes collect extra remanence compared with ideal coercivity'
            '  windows (e.g. SD magnetite: medium axis ~5 % instead of ~2 %; greigite ~23 % instead of ~15 %).'
            '  The results box gives both values; the difference is the orthogonal-axis leakage.'
            '- The three axis components can sum to slightly more than one single-axis IRM (diagonal grains project onto two axes).'
            ''
            'Main assumptions'
            '- Non-interacting uniaxial grains; MD and PSD grains are treated with the same switching geometry (approximation).'
            '- Real data still need vector correction, axis bookkeeping and thermal-alteration checks.'
            ''
            'Thermal unblocking and normalization'
            '- Uses the same K(T) Neel-Brown kernel as Tab 8, including grain-size distributions and the Tab 8 "Plateau hold (min)" value.'
            '- Curves are divided by the modeled three-axis IRM at 20 C, so the total starts at 1. Grains unblocked at room'
            '  temperature cannot hold the IRM and are excluded.'
            '- Only the TD-48 plateau time enters (default 50 min); the ramp adds a negligible equivalent time (Berndt et al. 2021).'
            ''
            'LAMP equipment'
            '- ASC IM-10-30, ASC TD-48 SC and AGICO JR-6.'
            ''
            'References'
            '- Lowrie, W. (1990). Geophys. Res. Lett., 17(2), 159-162. doi:10.1029/GL017i002p00159'
            '- Stoner, E.C., & Wohlfarth, E.P. (1948). Phil. Trans. R. Soc. A, 240, 599-642. doi:10.1098/rsta.1948.0007'
            '- Pullaiah, G., Irving, E., Buchan, K.L., & Dunlop, D.J. (1975). Earth Planet. Sci. Lett., 28, 133-143. doi:10.1016/0012-821X(75)90221-6'
            '- Kent, D.V., & Miller, J.D. (1987). Geophys. Res. Lett., 14(4), 327-330. doi:10.1029/GL014i004p00327'
            '- Berndt, T.A., Chang, L., Paterson, G.A., & Cao, C. (2021). Geophys. J. Int., 224(2), 1116-1126. doi:10.1093/gji/ggaa514'
            };
    case 'forc'
        txt = {
            'FORC-STYLE CONCEPTUAL MAP'
            '========================='
            ''
            'What this tab represents'
            '- A teaching map in coercivity Bc versus interaction-field Bu space.'
            '- It is not a measured FORC distribution.'
            ''
            'Theory background'
            '- A true FORC distribution is a mixed second derivative of magnetization measured over many reversal curves.'
            '- FORC diagrams can separate SD central ridges, vortex/PSD broadening, MD low-coercivity features and interaction-field spreading.'
            ''
            'Main assumptions'
            '- Component positions and widths are prescribed from the mixture table.'
            '- No reversal-curve measurement, smoothing-factor selection or FORCinel/VARIFORC processing is performed.'
            ''
            'LAMP equipment reality'
            '- The current MATLAB tab is conceptual/proxy only.'
            '- The LAMP VFTB can measure FORCs up to 1 T and saves FORCinel-compatible files.'
            '- For measured FORC data use dedicated software such as FORCinel or VARIFORC.'
            '- Current result/export values remain conceptual density and feature proxies, not processed FORC rho(Hc,Hu).'
            };
    otherwise
        txt = {'No notes available for this tab.'};
end
end

function txt = helpText(topic)
switch topic
    case 'concepts'
        txt = {
            'BASIC CONCEPTS OF ROCK AND MINERAL MAGNETISM'
            '=============================================='
            ''
            'Magnetic susceptibility'
            '- Volume susceptibility: M = chi * H, dimensionless in SI.'
            '- Mass-specific susceptibility: chi_m = chi / density, in m^3/kg.'
            '- Low-field susceptibility should be measured in fields small enough that M is linear in H.'
            '- KLY-5 field-dependence tests are included because some sediments are not perfectly linear.'
            ''
            'Frequency-dependent susceptibility'
            '- chi_fd% = 100 * (chi_LF - chi_HF) / chi_LF.'
            '- SP grains with tau comparable to the observation period contribute differently at LF and HF.'
            '- Paramagnetic dilution can reduce chi_fd% even when SP grains are present.'
            ''
            'Induced and remanent magnetization'
            '- Each magnetic grain acts like a tiny compass needle; magnetization is the sum of all the needles.'
            '- Induced magnetization exists only while a field is applied, like a paperclip held by a magnet.'
            '- Remanent magnetization stays after the field is removed, like a needle stroked with a magnet. It is what lets rocks'
            '  record the Earth''s magnetic field.'
            '- Quartz, calcite, feldspar and clays carry no remanence. The small fraction of iron oxides and sulfides does.'
            ''
            'Hysteresis parameters: what they tell you (Tabs 4 and 5)'
            '- A loop is M measured while the field sweeps from + to - and back. It gives Ms, Mrs and Hc. The backfield curve, measured'
            '  with the field off after each step, gives Hcr. Tab 4 explains each parameter.'
            '- How much magnetic mineral?   Ms, Mrs, susceptibility: sediment source, volcanic ash, ice-rafted layers, soil, pollution.'
            '- Which mineral?               Hcr and saturation at 1 T: tens of mT magnetite; hundreds of mT hematite; > 1 T goethite.'
            '- What grain size?             Mrs/Ms and Hcr/Hc: coarser = more energetic transport; finer = soil formation or bacterial'
            '                               magnetite; loss of the finest grains = reductive dissolution.'
            '- Good paleomagnetic recorder? SD and small PSD grains hold stable remanence; MD grains are easily overprinted.'
            '- Amount changes Ms and Mrs only. Mineral and grain size change Hc, Hcr and both ratios.'
            '- One Day-plot point has no unique meaning: mixtures, SP grains, oxidation, stress and interactions all move it'
            '  (Roberts et al. 2018). Combine it with IRM unmixing, S-ratio/HIRM, FORC and thermomagnetic data (Liu et al. 2012).'
            ''
            'Domain/component abbreviations used in the mixture table'
            '- SP = superparamagnetic: high susceptibility, unstable remanence, strong frequency dependence near the blocking boundary.'
            '- SD = single-domain: stable remanence, high ARM efficiency, relatively high Mrs/Ms.'
            '- PSD = pseudo-single-domain / vortex-like: intermediate behavior that can mimic mixtures on Day plots.'
            '- MD = multi-domain: domain-wall behavior, low remanence efficiency, low coercivity.'
            '- HARD = high-coercivity remanence: hematite/goethite-like or other hard components.'
            '- PARA = paramagnetic background; DIA = diamagnetic background. Both are linear/non-remanent in normal protocols.'
            ''
            'Magnetic anisotropy'
            '- Shape anisotropy depends on demagnetizing factors; elongated grains usually increase coercivity.'
            '- Magnetocrystalline anisotropy reflects crystal structure and easy axes.'
            '- Stress/magnetoelastic anisotropy can modify coercivity and remanence in natural samples.'
            '- AMS describes the susceptibility tensor with K1 >= K2 >= K3, Pj and T.'
            ''
            'Scientific status of the model'
            '- LAMP_M3E is a forward teaching and experiment-planning simulator, not a measured-data inversion package.'
            '- Magnetic properties (Ms, chi, Mrs/Ms, coercivity) come from published values. Some values are interpolated, extrapolated or assumed: docs/MODEL_IMPLEMENTATION.md labels every one.'
            '- Hysteresis, IRM, ARM, AF demagnetization and the Lowrie test share one coercivity distribution per component. Thermal curves and room-temperature remanence share one blocking model.'
            '- Not included: magnetostatic interactions, vortex-state physics, oxidation, stress and cation substitution other than Ti.'
            '- Results have not yet been calibrated with LAMP measurements. Use them for trends and planning.'
            ''
            'Key physical ideas'
            '- Magnetic minerals differ enormously in strength: magnetite Ms ~92 Am2/kg, hematite ~0.5, goethite ~0.1. A sediment with six times more hematite than magnetite (by mass) is still magnetite-dominated in chi, Ms and SIRM; hematite shows up mainly in HIRM and the hard part of the backfield curve.'
            '- Grain size controls coercivity continuously: highest for SD magnetite (~50 mT), falling through PSD (~30 mT at 0.4 um) to MD (~10 mT and below), and lower again for near-SP grains (thermal activation).'
            '- In MD grains the internal demagnetizing field limits susceptibility to ~1/N and coercivity to ~N*Mrs, which is why MD loops are narrow.'
            '- One coercivity distribution per component. Each mineral x domain population has a cumulative log-Gaussian switching-field distribution (Kruiver et al. 2001). IRM acquisition, backfield, AF demag, the Lowrie coercivity windows and the hysteresis loop all read from it, so a change in grain size or shape moves all of them together.'
            '- Self-consistent Day plot. The loop splits each population into a remanent part (Mrs/Ms = 0.5 for SD, Stoner & Wohlfarth 1948) that switches according to that distribution, and a reversible part that vanishes at zero field (Fabian & von Dobeneck 1997). Hcr/Hc then emerges from the physics: ~1.2 for SD (identical SD grains give 1.09, Wohlfarth 1958), ~1.7 for PSD (0.4 um), >4 for MD (5 um) (Day et al. 1977; Dunlop 2002).'
            '- Blocking temperature depends on grain size and time. A grain unblocks when its relaxation time tau = tau0*exp(K V/kT) drops below the time it spends at temperature (Neel 1949). Because the anisotropy K weakens on heating (K ~ Ms^2 for magnetite, ~Ms^4 for hematite; Pullaiah et al. 1975; Kent & Miller 1987), coarse grains unblock just below the Curie/Neel point and fine grains much lower. A longer hold lowers the blocking temperature, but only logarithmically.'
            '- Only the TD-48 plateau matters. Converting the heating ramp to an equivalent hold (Berndt et al. 2021) gives seconds to tens of seconds, negligible against a 45-60 min plateau.'
            '- Laboratory vs geological time. The same law predicts that a remanence unblocking at T in a 50 min lab step would unblock at a lower temperature over 10^5 yr (Pullaiah nomogram); Tab 8 reports this natural-equivalent T50.'
            '- Use it to build intuition, choose experiments and check qualitative consistency among LAMP protocols.'
            };
    case 'minerals'
        txt = {
            'MAGNETIC MINERALS REPRESENTED'
            '============================='
            ''
            'Magnetite'
            '- Strong ferrimagnet; Tc about 580 deg C.'
            '- Verwey transition near 120 K may appear in low-T chi(T) or M(T).'
            '- Excellent recorder when SD or small PSD.'
            ''
            'Titanomagnetite'
            '- Lower and composition-dependent Tc. The Titanomagnetite selector (Model panel) sets the composition,'
            '  TMx = 100 x in Fe(3-x)Ti(x)O4. Tc and Ms change together; chi, field dependence and coercivity follow.'
            '      TM         10    20    30    35    40    50    60'
            '      Tc (C)     518   456   390   357   322   250   176'
            '      Ms (kA/m)  425   369   314   286   258   202   146'
            '- Which one? Subduction-zone volcanoes cluster near TM30-TM37: Lascar (Chile) 0.31, Soufriere Hills 0.29, Novarupta 0.35,'
            '  Mt St Helens 0.37 (Jackson & Bowles 2018). Deception Island tephra: 41-70 % ulvospinel (published mineral chemistry).'
            '  Fresh ocean-floor basalt: TM60. Default TM35. Measure Tc (VFTB M(T) or chi(T)) and pick the closest value.'
            '- Limits: pure Fe-Ti spinel only. Al, Mg, oxidation (titanomaghemite) and cation ordering also shift Tc.'
            '- Common in igneous and volcaniclastic sources.'
            '- Important because Curie temperature shifts with Ti content.'
            ''
            'Maghemite'
            '- Oxidized spinel, strong ferrimagnetic susceptibility.'
            '- Can alter or invert toward hematite during heating.'
            '- Common in soils/pedogenic settings.'
            ''
            'Hematite'
            '- Weak ferromagnet above Morin transition, antiferromagnetic below it.'
            '- Grains below ~27.5 nm are superparamagnetic at room temperature (pure hematite; ~17 nm for'
            '  Al-hematite; Jiang et al. 2014). The table accepts an SP % for hematite; Domains from size assigns it.'
            '- Neel temperature about 675 deg C.'
            '- High coercivity and hard IRM component; common in oxidized sediments.'
            ''
            'Goethite'
            '- Antiferromagnetic iron oxyhydroxide; very high coercivity, low magnetization.'
            '- Neel temperature 120 deg C (Ozdemir & Dunlop 1996): goethite cannot hold remanence above it. A hard'
            '  component that disappears by about 120-130 deg C in the Lowrie test is the diagnostic sign of goethite.'
            '- SP/SD threshold: rods ~100-120 nm long and ~30-40 nm wide (Jiang et al. 2026), entered in the table as the'
            '  equivalent-volume size, ~59 nm. Finer goethite carries no stable remanence at room temperature.'
            '- Dehydrates around 250-400 deg C, often producing irreversible chi(T) behavior.'
            '- May not saturate fully at 2.7 T.'
            ''
            'Greigite and pyrrhotite'
            '- Ferrimagnetic iron sulfides common in reducing sediments.'
            '- Transition/alteration behavior around 300-350 deg C can be diagnostic.'
            '- Heating in air can alter them quickly; argon runs are preferred for chi(T).'
            ''
            'Paramagnetic silicates and quartz/calcite'
            '- Do not carry stable remanence in normal laboratory protocols.'
            '- Can dominate bulk susceptibility or dilute chi_fd and ARM ratios.'
            ''
            'Bloch-Weiss exponent beta'
            '- Magnetite / titanomagnetite / maghemite / greigite / pyrrhotite: beta = 0.43 (value of magnetite, Dunlop & Ozdemir 1997; assumed for the others).'
            '- Hematite / goethite: beta = 0.50 (mean-field default near the Neel temperature).'
            '- beta is a per-mineral field P.beta_bloch, editable through mineralProperties(); it controls only the M(T) curve in Tab 10.'
            ''
            'Thermal-unblocking anisotropy'
            '- Each mineral carries a room-temperature effective anisotropy K20 (Keff_kJm3), an attempt time tau0 = 1e-9 s and an'
            '  exponent n in K(T) = K20 * [Ms(T)/Ms(20 C)]^n, used to compute blocking temperatures for every grain size.'
            '                            K20 (kJ/m3)   n    basis for n'
            '    Magnetite               13            2    shape anisotropy, Hk ~ Ms (Pullaiah et al. 1975)'
            '    Titanomagnetite         10.1          2    teaching assumption; TM35, 13 at TM0 to 8 at TM60'
            '    Maghemite               13            2    teaching assumption (as magnetite)'
            '    Hematite                9.4           4    K20 from the 27.5 nm SP/SD size (Jiang et al. 2014); n: Pullaiah et al. (1975)'
            '    Goethite                0.97          4    K20 from the SP/SD size of Jiang et al. (2026); n by analogy with hematite'
            '    Greigite                13            2    teaching assumption'
            '    Pyrrhotite              20            2    teaching assumption'
            '- K20 values remain uncalibrated teaching defaults (not covered by). The Curie/Neel reference Tub is the ceiling: no grain'
            '  of that mineral blocks above it.'
            ''
            'Calibrated room-temperature properties'
            '                       Ms        Ms       chi           Bhalf   DP     sources'
            '                       kA/m      Am2/kg   1e-6 m3/kg    mT'
            '    Magnetite          480       ~92      596 (SP 1000) 50 SD   0.15   D&O97 T3.1; Dunlop 2021; Heider 1996*; Egli 2004'
            '    Titanomagnetite    286       ~57      365           62 (t)  0.15   TM35, from the composition selector'
            '    Maghemite          380       ~78      360           55 (t)  0.15   D&O97 T3.1; Dearing 1999'
            '    Hematite           2.5       ~0.48    0.6           400     0.44   Dunlop 2021; Ozdemir & Dunlop 2014; Kruiver 2001'
            '    Goethite           0.43      0.10     0.7           4000    0.40   Dekkers 1988; Kruiver 2001; Rochette 2005'
            '    Greigite           239       59       320           70      0.15   Chang 2008; Roberts 2011'
            '    Pyrrhotite (4C)    80        ~17      30            95      0.15   Dunlop 2021; Dekkers 1988'
            '    Paramag silicate   -         -        0.15          -       -      illite/chlorite (Dearing 1999)'
            '    Quartz/calcite     -         -        -0.0053       -       -      Dearing 1999'
            '  (t) = no direct literature value found; teaching value. * as summarized by Dearing (1999).'
            '- kappa (SI) = chi x density is what the kernels use; Ms enters in A/m. Mass values = volume value / mixture density.'
            ''
            'Per-domain factors (magnetite literature, applied to all ferrimagnets)'
            '                 SP      SD      PSD     MD      Hard (ferrimagnet)'
            '    Mrs/Ms       0.50*   0.50    0.18    0.02    0.50     Dunlop 2021 Table 1; Stoner & Wohlfarth 1948'
            '    (* blocked SP grains only; the unblocked share carries none)'
            '    chi ratio    1.68    1       1       1       0.30     Dearing 1999 (SP 1000 vs 596); Heider 1996: SD-MD constant'
            '    Bhalf mult.  0.35    size    size    size    3        Egli 2004 (PD/EX 17-18 mT); shape-anisotropy limit'
            '    DP           0.31    0.15    0.36    0.40    0.25     Egli 2004 (PD/EX 0.30-0.32, BS/BH 0.11-0.17, D 0.36)'
            '- Hematite Mrs/Ms 0.60 (0.5-0.7, Ozdemir & Dunlop 2014); goethite 0.50 (assumption: goethite does not saturate, Rochette et al. 2005).'
            '- Hard (ferrimagnet) and the SP/Hard chi ratios are teaching assumptions; everything else has a literature anchor.'
            ''
            'Grain-size law for coercivity'
            '- Bhalf = P.Bhalf x domain multiplier x m(d_eff), m = (d_ref/d_eff)^n for d_eff > d_ref and m = 1 below (min 0.1).'
            '- d_eff = geometric-mean size of that component (row lognormal x soft domain window; when the table assigns more to a'
            '  domain than the size distribution supplies, the remainder takes sizes typical of the domain window).'
            '                        d_ref (nm)   n'
            '    Magnetite family    60           0.27   gives ~30 mT at 0.4 um (Egli 2004 detrital D 29 mT), 10-18 mT MD'
            '    Hematite            500          0.25'
            '    Goethite            1000         0.20'
            '    Pyrrhotite          200          0.44   B1/2 ~18 -> 100 mT from 250 um to < 5 um (Dekkers 1988)'
            '- Plateau below d_ref: magnetite coercivity is highest for SD grains and lower for 0.025-0.065 um (thermal activation;'
            '  Dunlop 2021 Table 1), so finer grains are not made harder than SD.'
            '- Resulting pure magnetite (model): SD 80 nm Bhalf 49 mT; PSD 0.4 um 30 mT; MD 5 um 16 mT; MD 50 um 8 mT; SP 17.5 mT.'
            ''
            'Caution'
            '- Values are representative literature values; natural minerals vary (composition, oxidation, stress, Al substitution).'
            '- Absolute outputs are only as realistic as the composition entered. Use the Magnetic fraction % basis with a known or'
            '  estimated concentration (typically 0.01-1 mass % magnetic minerals in sediments) to compare with measured bulk values.'
            };
    case 'equations'
        txt = {
            'KEY EQUATIONS AND APPROXIMATIONS'
            '================================'
            ''
            'Susceptibility and frequency dependence'
            '- M = chi * H. Reference: Tauxe (2010); Dunlop & Ozdemir (1997).'
            '- chi_fd% = 100 * (chi_LF - chi_HF) / chi_LF. Reference: Bartington MS2 manual; Dearing-style environmental magnetism practice.'
            '- Debye-style SP dispersion: chi(f) = chi0 / (1 + (2*pi*f*tau)^2). Reference: Hrouda (2011); Egli (2009).'
            '- Neel-Brown relaxation: tau = tau0 * exp(Keff V/kBT). Reference: Neel/Bean & Livingston; Dunlop & Ozdemir (1997).'
            '- Room-temperature blocking: in every tab, the remanence of a population is Ms x (Mrs/Ms) x the'
            '  fraction of its grains blocked at 20 deg C for 100 s, averaged over its size distribution. Example: an all-SP'
            '  magnetite row with a 20 nm median still has a blocked coarse tail, which gives it a small, soft remanence.'
            '- Stable-remanence filter: a grain carries a stable remanence over a measurement time Tobs only if tau > Tobs. The reference conditions are S.tempC_ref (20 C) and S.Tobs_s_ref (100 s, JR-6 spinner). For chi(f) (Tab 1) the observation time depends on frequency, Tobs(f) = 1/(2*pi*f), and enters through the Debye factor.'
            ''
            'Langevin response'
            '- L(x) = coth(x) - 1/x. Reference: Bean & Livingston (1959); Dunlop & Ozdemir (1997).'
            '- M_SP(H) = Ms * L(H/H0); chi_SP(H) is approximated from dL/dH in this teaching model.'
            ''
            'Hysteresis (self-consistent with IRM and backfield)'
            '- Per component: Ms_i = phi_i*Ms(mineral), with phi = volume fraction and Ms in A/m; Mrs_i = Ms_i*MrsMs(mineral,d)*s*(1+0.2*dN), with s = blocked fraction.'
            '- Descending branch: M(B) = sum Mrs_i*[F_i(Bmax) - 2 F_i(|B|)] for B<0 (sum Mrs_i*F_i(Bmax) for B>=0) + sum (Ms_i - Mrs_i)*tanh(B/Brev_i).'
            '- Brev_i = mu0*Ms*(1 - MrsMs)/kappa_i: the reversible part has initial slope kappa_i, the calibrated susceptibility. For MD grains'
            '  kappa ~ 1/N, which reproduces the MD relation Hc ~ N*Mrs (Dunlop & Ozdemir 1997). Para/dia add kappa*H in the same units.'
            '  Ascending branch: M_asc(B) = -M_desc(-B). F_i is the SAME CLG as in IRM/AF (Bhalf_i, DP_i incl. shape and size multipliers).'
            '- Hcr: zero of the DC demagnetization sum Mrs_i*[F_i(Bmax) - 2 F_i(B)] of the same components, so Hc, Mrs/Ms and Hcr share one distribution.'
            '- Irreversible + reversible decomposition after Fabian & von Dobeneck (1997). Anchors: Stoner & Wohlfarth (1948) Mrs/Ms = 0.5 and'
            '  Hcr/Hc = 1.09 for identical randomly oriented uniaxial SD grains, larger for distributed switching fields (Wohlfarth 1958).'
            '  Results for pure magnetite: SD 80 nm Hcr/Hc 1.20, Mrs/Ms 0.50; PSD 0.4 um 1.73, 0.18; MD 5 um 4.35, 0.02; MD 50 um 2.84, 0.02 (Day et al. 1977; Dunlop 2002).'
            ''
            'IRM acquisition, AF demagnetization and backfield (one CLG per component)'
            '- Cumulative log-Gaussian coercivity CDF used by all three:'
            '    F_i(B) = 1/2 * (1 + erf((log10(B) - log10(Bhalf_i))/(sqrt(2) DP_i))).'
            '  Bhalf_i = P.Bhalf * BhalfDomMult(d) * m(d_eff) * shapeHcMult;  DP_i = DPdom(mineral,d)  (Help > Minerals).'
            '  m(d_eff) = (d_ref/d_eff)^n for d_eff > d_ref, 1 below; d_eff = effective size of the component (computed once in S.BhalfDom).'
            '- IRM acquisition:   IRM(B)  = sum amp_i * F_i(B). Reference: Kruiver et al. (2001); Robertson & France (1994); Maxbauer et al. (2016).'
            '- AF demag: M(AF)/M0 = sum amp_i * (1 - F_i(AF)). Same distribution as IRM, so MDF and B1/2 shift together. Reference: Lowrie & Fuller (1971); Kruiver et al. (2001).'
            '- Backfield:         back(|Bback|) = sum amp_i * (F_i(Bsat) - 2 F_i(|Bback|)) / SIRM, Bsat = highest acquisition field.'
            '- S-ratio = -IRM(-300)/SIRM; HIRM = (SIRM + IRM(-300))/2, IRM(-300) signed (Roberts et al. 2020).'
            '- GAP(B) = dIRM / dlog10(B).'
            ''
            'AMS invariants'
            '- L = K1/K2; F = K2/K3; Pj and T follow Jelinek-style magnetic-fabric notation. Reference: Jelinek (1981).'
            '- Pj = exp(sqrt(2 * sum((ln Ki - mean(ln K))^2))).'
            '- T = (2*ln(K2) - ln(K1) - ln(K3)) / (ln(K1) - ln(K3)).'
            ''
            'Temperature functions'
            '- Curie/Neel behavior is approximated with logistic transition functions. Reference markers come from Dunlop & Ozdemir (1997) and mineral-specific thermal literature.'
            '- Hopkinson peak: phenomenological Gaussian enhancement just below Tc.'
            '- Verwey/Morin anomalies: smooth step functions near 120 K and 263 K. References: Verwey (1939); Morin (1950).'
            '- Spontaneous magnetization: Ms(T) = Ms(0) * (1 - T/Tc)^beta, with a per-mineral beta stored as P(i).beta_bloch. Defaults: 0.43 for the magnetite/titanomagnetite/maghemite/greigite/pyrrhotite group (value of magnetite, Dunlop & Ozdemir 1997; assumed for the others); 0.50 for hematite and goethite (mean-field default near the Neel temperature). References: Bloch (1930); Dunlop & Ozdemir (1997) ch. 3.'
            ''
            'Thermal unblocking (Pullaiah nomogram)'
            '- Blocking condition with temperature-dependent anisotropy, solved for every grain size (blockingTemperatureKT):'
            '    K(Tb) * V / (k_B * Tb) = ln(T_obs / tau0),   K(T) = K20 * [m(T)/m(20 C)]^n,   m(T) = (1 - T/Tub)^beta.'
            '  K20 = room-temperature Keff (prop Keff_kJm3); beta = Bloch-Weiss exponent (prop beta_bloch); n = prop Kexp_n:'
            '  n = 2 for shape anisotropy (K = Ms*Hk/2 with Hk ~ Ms; Pullaiah et al. 1975 magnetite case), n = 4 for hematite'
            '  (Pullaiah et al. 1975, as summarized by Kent & Miller 1987). Titanomagnetite, maghemite, greigite and pyrrhotite use'
            '  n = 2 and goethite uses n = 4 as teaching assumptions; no Pullaiah-specific values exist for them.'
            '- The left-hand side falls to zero at Tub, so Tb < Tub for every grain and coarse grains approach Tub asymptotically.'
            '- Thermal demag survival of a population: M(T) = sum over sizes of w(d) * [Tb(d) > T], with w(d) the lognormal'
            '  size distribution times the soft domain-membership curve, and a 5 C logistic instead of a sharp step. MD grains keep'
            '  a logistic centered on Tub. The same kernel drives Tab 11.'
            '- Normalization: M0 = modeled NRM at 20 C over the JR-6 measurement time (S.Tobs_s_ref = 100 s). Unheated steps'
            '  (T <= 20 C) equal M0, so M/M0 = 1 at the first 20 C step.'
            '- Natural-equivalent curve: the same kernel with T_obs = 10^5 yr. The Pullaiah ratio ln(T_geol/tau0)/ln(T_lab/tau0)'
            '  (~1.72 for a 50 min plateau vs 10^5 yr, tau0 = 1e-9 s; ~2.0 for 60 s) sets how far the two curves separate.'
            '- Step profile: only the plateau enters T_obs. The heating ramp converts to an equivalent isothermal time'
            '    t_eff = [T/r * (1 - T/Tc)] / ln[(2T/(r*tau0)) * (1 - T/Tc)]   (r = heating rate, K/s)'
            '  (Berndt et al. 2021, eq. 3, after York 1978 and Dodson & McClelland-Brown 1980). For LAMP ramps (15-25 min to the'
            '  step temperature) t_eff is ~1-40 s; cooling adds a similar or smaller amount. Against a 45-60 min plateau this is'
            '  negligible. Reference: Berndt, Chang, Paterson & Cao (2021) GJI 224, 1116-1126, doi:10.1093/gji/ggaa514.'
            '- References: Neel (1949); Pullaiah, Irving, Buchan & Dunlop (1975) EPSL 28, 133-143 (doi:10.1016/0012-821X(75)90221-6);'
            '  Kent & Miller (1987) GRL 14, 327-330 (doi:10.1029/GL014i004p00327); Dunlop & Ozdemir (1997) ch. 8.'
            ''
            'Demagnetization and derivative spectra'
            '- Step spectra are calculated directly from the laboratory-style treatment grid.'
            '- Smoothed spectra use dense spline resampling, Gaussian smoothing, and numerical first derivatives.'
            '- Transition/removal intervals are estimated from second-derivative zero crossings around first-derivative peaks.'
            '- These derivatives are visualization and peak-picking aids; they do not add information beyond the original steps.'
            ''
            'Absolute mixture properties'
            '- Volume fractions phi_i come from the table (Mass % converted with library densities; Relative model % taken as volume %).'
            '- kappa_mix = sum phi_i*kappa_i(d) (SI);  Ms_mix = sum phi_i*Ms_i (A/m);  SIRM = sum phi_i*Ms_i*MrsMs_i*F_i(2700 mT).'
            '- rho_mix = sum phi_i*rho_i;  chi = kappa/rho (m3/kg);  mass Ms, Mrs, SIRM = volume value/rho (Am2/kg).'
            '- Assumes the table rows describe the whole specimen. Plots stay normalized; the numbers appear in results boxes and in'
            '  the MixtureAbsoluteProperties export.'
            ''
            'Lowrie three-axis IRM'
            '- The three fields (2.7 T, 0.4 T, 0.1 T) are applied in turn to randomly oriented Stoner-Wohlfarth grains; each axis then unblocks with the kernel of Tab 8.'
            '- The method follows Lowrie (1990). Real data require orthogonal vector bookkeeping.'
            };
    case 'plots'
        txt = {
            'PLOT GUIDE'
            '=========='
            ''
            '1 chi(f)'
            '- Purpose: show whether low-field susceptibility changes with observation frequency; useful for detecting relaxing SP/near-blocking grains.'
            '- Frequency sweep with MS2 LF/HF and KLY-5 frequency markers.'
            '- Component bars show SP, stable ferrimagnetic, paramagnetic and diamagnetic contributions, with values repeated in the results box.'
            ''
            '2 chi(H)'
            '- Purpose: test whether susceptibility is field independent or nonlinear over the KLY-5 range.'
            '- KLY-5 field-amplitude dependence from 5 to 750 A/m.'
            '- An increase with field indicates grains with domain walls (Ti-rich titanomagnetite, pyrrhotite, coarse hematite); a small decrease indicates near-threshold SP grains. The overlay is the normalized dchi/dH; kHd is in the results box.'
            ''
            '3 AMS'
            '- Purpose: visualize magnetic fabric/anisotropy expected from the mixture and shape settings.'
            '- Angular response and principal susceptibility summary.'
            '- Pj and T describe anisotropy degree and fabric shape.'
            ''
            '4 Hyst/Day'
            '- Purpose: visualize coercivity, remanence efficiency and Day-plot position for the mixture.'
            '- Hysteresis loop with component curves.'
            '- Day point uses Hcr from modeled backfield rather than a fixed multiplier; the results box gives a broad Day-region proxy and warns about mixture/interactions ambiguity.'
            '- The loop and its Hcr are built from the same switching-field distributions as the IRM curves (Tab 5); the results box lists both Hcr values. Pure SD/PSD/MD magnetite fall in the SD/PSD/MD Day regions.'
            '- The results box gives absolute Ms, Mrs (Am2/kg) and para+dia chi. Weak minerals (hematite: Ms ~200 x lower than magnetite) contribute in proportion to their real magnetization.'
            ''
            '5 IRM'
            '- Purpose: separate low-, medium- and high-coercivity remanence contributions.'
            '- Acquisition curve, spline+Gaussian acquisition curve, GAP derivative and backfield curve.'
            '- Acquisition and backfield step lists are editable at the top of the tab.'
            '- Metrics include B1/2, Hcr, S-ratio, HIRM, GAP peak and 50% slope bounds, and absolute SIRM and HIRM (Am2/kg).'
            '- The backfield curve starts from the IRM reached at the strongest pulse and is plotted as IRM/SIRM; S-ratio = -IRM(-300)/SIRM and HIRM/SIRM = (1 + IRM(-300)/SIRM)/2 with IRM(-300) signed (Roberts et al. 2020). HIRM is ~0 for magnetite and ~1 for hematite.'
            ''
            '6 ARM'
            '- Purpose: highlight fine stable SD/small PSD ferrimagnetic grains that acquire ARM efficiently.'
            '- ARM acquisition, pARM window proxy and ARM carrier-contribution bars.'
            '- ARM/pARM AF steps are editable at the top of the tab.'
            '- ARM carrier bars summarize modeled SP/viscous, SD, PSD, MD and Hard contributions.'
            '- Ratios are qualitative grain-size indicators.'
            ''
            '7 AF demag'
            '- Purpose: evaluate remanence stability to alternating-field treatment and identify AF removal intervals.'
            '- Scalar M/M0 decay and removal spectrum.'
            '- AF demag steps are editable at the top of the tab.'
            '- Black/gray points are the experimental-step version; blue curves are spline+Gaussian smoothed visualizations.'
            '- Red labels identify peak AF values in the smoothed removal spectrum; interval estimates use second-derivative zero crossings.'
            '- MDF is where M/M0 = 0.5.'
            '- AF demagnetization uses the coercivity distribution of the IRM curves (Tab 5), so the IRM B1/2 and the AF MDF move together (Kruiver et al. 2001; Lowrie & Fuller 1971).'
            ''
            '8 Thermal demag'
            '- Purpose: identify unblocking-temperature intervals and possible thermally unstable/alteration-prone components.'
            '- Scalar remanence survival and unblocking-temperature spectrum.'
            '- Thermal steps are editable at the top of the tab.'
            '- Black/gray points are the experimental-step version; blue curves are spline+Gaussian smoothed visualizations.'
            '- Red labels identify peak unblocking-temperature values in the smoothed spectrum.'
            '- Use with caution because chemical alteration is simplified.'
            '- M/M0 is relative to the modeled 20 C NRM (first 20 C point = 1); unblocking uses K(T) Neel-Brown blocking over grain-size distributions; the "Plateau hold (min)" field (default 50 min) changes the curve, mostly for fine grains.'
            ''
            '9 full chi(T)'
            '- Purpose: connect low-temperature transitions with high-temperature susceptibility changes and alteration.'
            '- Conceptually stitches CS-L and CS4 Kappabridge behavior.'
            '- Shows low-T anomalies, high-T transitions and alteration irreversibility.'
            '- Positive and negative derivative peaks of BOTH heating and cooling curves are marked on the lower plot. Heating peaks are labeled in black; cooling peaks in red with "(cool)" suffix. Peaks that appear only on cool-down indicate irreversible mineral change during heating.'
            ''
            '10 VFTB M(T)'
            '- Purpose: show in-field magnetization changes with temperature in the VFTB.'
            '- VFTB thermomagnetic curve and derivative.'
            '- More directly tied to magnetization than chi(T).'
            '- Positive and negative derivative peaks are marked and labeled on the lower plot.'
            '- The results box reports Peak_scale_rel, the pre-normalization max derivative amplitude, so peak strength can be compared across mixtures.'
            ''
            'Tabs 5, 7, 8, 9, 10'
            '- The results box of each of these tabs includes a Peak_scale_rel scalar. The smoothed derivative curves on the plot are normalized to peak 1 for peak-picking clarity, but Peak_scale_rel reports the pre-normalization max in relative-model units so mixture sensitivity is visible numerically.'
            '- Tab 9 additionally plots mineral-group derivatives (magnetite-group, hard minerals, para+dia) on the SAME amplitude scale as the bulk-heat derivative, and reports a Cool/heat peak ratio scalar as a reversibility diagnostic.'
            ''
            '11 Lowrie IRM'
            '- Purpose: combine coercivity windows with unblocking-temperature behavior for mineral identification.'
            '- Soft, medium and hard orthogonal IRM components during thermal demag.'
            '- Uses the Tab 8 thermal kernel and plateau hold time; the total starts at 1 (three-axis IRM at 20 C).'
            ''
            '12 FORC'
            '- Purpose: teach how coercivity and interaction-field structures can appear in FORC-style space.'
            '- Conceptual teaching map only; not a measured FORC distribution.'
            };
    case 'parameters'
        txt = {
            'PARAMETER REFERENCE'
            '==================='
            ''
            'General assumptions and recommended use'
            '- Mineral properties are literature-calibrated, but natural minerals vary; treat absolute outputs as order-of-magnitude predictions and compare shapes and ratios first.'
            '- Start with Relative model % for teaching; use Volume % or Mass % only when density assumptions are appropriate.'
            '- Use realistic step lists that bracket expected transitions; derivative peaks are unreliable when the step grid is too sparse.'
            '- Save scenario files when comparing alternative mixtures or protocols.'
            ''
            'Shared mixture table'
            '- min %: mineral abundance in the bulk sample. Table edits are pending until Apply mixture is pressed.'
            '- size nm: representative median/central grain size; affects SP relaxation, field response and domain-from-size estimates.'
            '- SP/SD/PSD/MD/Hard/Para/Dia %: component distribution inside each mineral row; forbidden cells are grayed out.'
            '- ShapeID: 1 equant, 2 platy, 3 elongated, 4 needle/chain.'
            '- Shape model: Ellipsoid ΔN uses ShapeID aspect-ratio presets to estimate demagnetizing-factor contrast; Heuristic keeps the older simple multiplier.'
            '- Size spread (%): user-friendly name for coefficient of variation. It controls the width of the lognormal grain-size distribution used by Domains from size. Typical exploratory values: 10-50%; larger values produce broad mixtures.'
            '- Domains from size uses mineral-specific approximate thresholds with soft probabilistic boundaries and should be treated as a first-guess planning aid, not a definitive domain classification.'
            ''
            'Built-in sediment presets'
            '- Marine clay + biogenic: clay/biogenic-rich, magnetically dilute, SD-magnetite-bearing starting hypothesis.'
            '- Marine silt-VF sand: coarser detrital ferrimagnetic carriers with abundant quartz/calcite.'
            '- Marine volcanic: titanomagnetite-rich volcanic siliciclastic endmember.'
            '- Marine granitoid: quartz/paramagnetic-silicate-rich granitoid siliciclastic endmember.'
            '- Fine glacial and Glacimarine: fresh glacial flour, with the latter diluted/mixed by marine clay and biogenic material.'
            '- Hemipelagic and Pelagic + biogenic: progressively more biogenic/diamagnetic dilution with fine SD magnetite.'
            '- Preset percentages and sizes are illustrative forward-model starting points. They are not universal facies definitions and must be adjusted to measured data and local provenance.'
            '- The size column represents modeled mineral/magnetic carrier size, not necessarily the bulk sediment grain-size class.'
            ''
            'Sample-scale controls'
            '- Anisotropy strength: bulk fabric amplitude (susceptibility and AMS only; not Ms or remanence).'
            '- Field/easy-axis angle: orientation proxy for angular response.'
            '- Fabric style: mixed, lineation-dominated or foliation-dominated.'
            '- Shape model controls particle-shape multipliers; it is separate from the bulk fabric controls.'
            '- ARM bias and ARM AF peak: laboratory ARM controls.'
            '- M(T) field: inducing field for VFTB thermomagnetic curves.'
            '- Goethite alteration: activates a simplified 280-350 deg C alteration effect.'
            '- Tabs 5-8 and 11 have editable comma-, space-, or min:step:max treatment-step lists. Recommended practice: include dense steps around derivative/removal peaks.'
            ''
            'Derivative-smoothing control'
            '- Smoothing (pts): Gaussian half-width applied to the derivative plots in Tabs 5, 7, 8, 9 and 10. Default 15; range [3, 40]. Sigma follows halfWidth/3 automatically.'
            '- Lower values (5-8): expose narrower peaks, useful to separate closely-spaced Curie/coercivity components.'
            '- Higher values (20-30): merge nearby peaks and stabilize the derivative on sparse or noisy step grids.'
            ''
            'Model constants'
            '- mineralProperties() + addCalibratedProperties(): Ms (kA/m and Am2/kg), chi and kappa per domain, Mrs/Ms per domain, Bhalf reference, domain Bhalf multipliers, DP per domain, size law (d_ref_nm, exponent), Tc, Tub, alteration terms, density, beta_bloch. P.Mamp holds Ms in kA/m and P.chiAmp holds kappa (SI).'
            '- domainProperties(): domain names and the fallback width of the reversible magnetization. armEfficiency(): chiARM/SIRM per mineral and domain.'
            '- Mineral % column: accepts 3 decimals (0.001 % = 10 ppm) so realistic concentrations can be entered.'
            '- S.tempC_ref (20 deg C) and S.Tobs_s_ref (100 s): reference conditions for the Neel-Brown SP-blocking filter, fixed at the LAMP JR-6 protocol values. Not exposed as UI controls because they do not vary in LAMP experiments. They also define which grains carry the NRM/IRM at room temperature (M0) in Tabs 8 and 11.'
            ''
            'Thermal-demag parameters'
            '- Plateau hold (min), Tab 8: time at each step temperature, counted from when it is reached; default 50 min (LAMP TD-48: 15-25 min ramp, 45-60 min plateau, 10-15 min cooling). Ramp and cooling add < ~1 min of equivalent time (Berndt et al. 2021) and are ignored. Also used by Tab 11.'
            '- S.Tobs_geol_s: 10^5 yr, fixed; time scale of the natural-equivalent curve and T50 in Tab 8.'
            '- Keff_kJm3, tau0_s and Kexp_n per mineral (Help > Minerals): anisotropy at 20 C, attempt time, and exponent of K(T) = K20*[Ms(T)/Ms(20 C)]^n.'
            '- Size and Size spread (Tab 0) also set the grain-size distribution used for thermal unblocking; each domain column uses the part of the distribution inside its soft size window.'
            ''
            'Hysteresis parameters'
            '- P.MrsMsDom: Mrs/Ms per mineral and domain (Help > Minerals). The same values weight remanence in Tabs 5-8 and 11.'
            '- Reversible saturation field Brev = mu0*Ms*(1 - Mrs/Ms)/kappa, so the loop initial slope equals the calibrated kappa. D.revFieldMult = 3 is only a fallback when kappa = 0.'
            '- instrumentRegistry(): TD-48, JR-6 and IM-10-30 entries cite the manuals or the website of the manufacturer. Manufacturer maxima are stored as *_manufacturer fields alongside the LAMP practical *_nominal maxima.'
            ''
            'Export behavior'
            '- Export active CSV writes the table behind the selected tab.'
            '- Export all writes all currently computed result tables.'
            '- Save mixture stores only the table; Save scenario file stores the table plus controls/steps.'
            '- AF and thermal demag tabs also write Spline and Peaks tables when Export all is used.'
            '- Full chi(T) and VFTB M(T) also write positive/negative derivative peak tables.'
            '- MagneticContributions (per magnetic mineral: mass % of the magnetic fraction, share of chi at MS2 LF, Ms and SIRM, and the absolute contributions; matrix row = share of the bulk); ConcentrationFromChi (after Estimate conc.: measured chi, chi of the magnetic fraction and of the matrix, estimated concentration); MixtureMetadata includes MagneticRelMassPct, MagneticConc_massPct and MagneticConcKnown.'
            '- MixtureAbsoluteProperties (density, kappa and chi at MS2 LF/HF, para+dia chi, Ms, Mrs after the loop field, SIRM at the highest IRM step, with the basis note). MineralParameterLibrary lists Ms, chi, kappa, Mrs/Ms and DP per domain, Bhalf reference and multipliers, and a calibration status per mineral.'
            '- Thermal demag also writes ThermalDemagPullaiah (lab/natural T50, Pullaiah ratio), ThermalDemagCarriers (median Tb and NRM share per mineral) and ThermalDemagNaturalEquivalent (lab vs 10^5 yr curves).'
            '- Hysteresis writes HysteresisBackfield (DC demag of the loop components) and DayMetrics with both Hcr values (loop and Tab 5) and the loop maximum field.'
            '- Plotted curves are relative unless an axis or results box gives units.'
            };
    case 'equipment'
        txt = {
            'LAMP EQUIPMENT SUMMARY' 
            '==============================================='
            ''
            'AGICO KLY5-A Kappabridge with CS4 and CS-L'
            '- Purpose: low-field susceptibility, its field dependence, AMS, and chi(T) with the CS4 and CS-L.'
            '- Frequency 1220 Hz; field 5-750 A/m (peak); sensitivity 2 x 10^-8 SI at 400 A/m; nominal volume 10 cm^3.'
            '- Measuring range: up to 0.5 SI at 750 A/m and 1 SI at 400 A/m. Absolute calibration +/- 3 %.'
            '- Specimens for AMS: cylinders of 25.4 x 22 mm or 20 mm cubes. The KLY5-A spins the specimen in three positions.'
            '- CS4: room temperature to 700 deg C, +/- 2 deg C, in air or argon; 0.25 cm^3 of powder or fragments.'
            '- CS-L: -192 to 0 deg C, +/- 2 deg C; 0.25 cm^3. It needs the CS4, liquid nitrogen and argon gas.'
            '- Source: AGICO KLY5 User Manual v1.0.1.'
            ''
            'Bartington MS2 with MS2B sensor'
            '- Purpose: rapid susceptibility and chi_fd%.'
            '- Frequencies 465 and 4650 Hz (+/- 1 %); field 250 uT (peak), about 200 A/m.'
            '- Calibrated for 10 cm^3 pots (1 %); use volume corrections for other holders.'
            '- chi_fd% = 100*(chi_LF - chi_HF)/chi_LF.'
            '- Source: Bartington MS2 Operation Manual OM0408/49 and brochure DS0020 (frequencies and field).'
            ''
            'AGICO LDA5 with PAM1'
            '- Purpose: AF demagnetization; ARM, pARM and weak pulses with the PAM1, an optional unit of the LDA5.'
            '- AF peak field: 0-200 mT with fast or extra fast decay; up to 150 mT with medium and 100 mT with slow decay.'
            '- PAM1: bias field 0-500 uT; pulses of 1-20 mT and 0.01-10 s. LAMP plans to acquire this unit.'
            '- Specimens: 25.4 mm cylinders (up to 23.5 mm high), 23.5 mm cubes, or 20 mm cubes with an adapter.'
            '- Source: AGICO LDA5/PAM1 User Manual v1.2.2.'
            ''
            'MAG Instruments VFTB (electromagnet version)'
            '- Purpose: hysteresis, IRM, backfield, M(T), susceptibility and FORCs. Files of FORCs can be read by FORCinel.'
            '- Field up to 1 T. LAMP calibration of October 2025: 983 mT at 30 A.'
            '- Temperature -180 deg C (liquid nitrogen) to 800 deg C; the highest advisable ramp is 60 deg C/min.'
            '- Range 10^-8 to 0.1 Am^2; sample up to 5 x 9 mm.'
            '- Source: MAG Instruments VFTB User Manual v3.'
            '- Hematite and goethite are not saturated at 1 T, so the Hcr of the loop (Tab 4) can differ from the Hcr after a 2.7 T'
            '  pulse (Tab 5). Quote the instrument and the maximum field with any Hcr.'
            ''
            'AGICO JR-6 spinner magnetometer'
            '- Purpose: remanence vector after NRM, AF, thermal, ARM, IRM and Lowrie steps.'
            '- Sensitivity 2.4 x 10^-6 A/m at high speed (87.7 rps) and 1.2 x 10^-5 A/m at low speed (16.7 rps).'
            '- Range up to 12,500 A/m; accuracy 1 %, +/- 2.4 x 10^-6 A/m.'
            '- The specimen is turned by hand to 2, 4 or 6 positions (only the JR-6A does it automatically).'
            '- Specimens: cylinders of 25.4 x 22 mm and 20 mm cubes; holders for 22.7 and 23.5 mm cubes on request.'
            '- Source: AGICO JR-6A/JR-6 User Manual v3.2 and v3.1.'
            ''
            'ASC Scientific TD-48SC thermal demagnetizer'
            '- Purpose: stepwise thermal demagnetization of NRM, IRM, ARM and Lowrie components.'
            '- 25 to 800 deg C (LAMP uses up to 700 deg C); accuracy +/- 10 deg C, repeatability +/- 1 deg C; 48 specimens.'
            '- Residual field below 10 nT with the oven oriented east-west.'
            '- The LAMP oven has the field coil (for paleointensity) and the controlled atmosphere chamber.'
            '- LAMP step: 15-25 min heating ramp, 45-60 min plateau, 10-15 min cooling. The plateau is counted from when the'
            '  target temperature is reached.'
            '- Only the plateau enters the model: converted to an equivalent hold (Berndt et al. 2021, eq. 3), the ramp adds ~20-35 s for a'
            '  300 deg C step and ~1-8 s for 500-560 deg C steps, less than 2.5 % of the plateau.'
            '- Source: ASC Scientific website.'
            ''
            'ASC Scientific IM-10-30 impulse magnetizer'
            '- Purpose: IRM and SIRM, backfield and three-axis IRM.'
            '- Coil #1: 3-60 mT. Coil #2: 30 mT-1.1 T. Coil #3: 0.15-2.7 T. Coil #4: 0.3-5 T.'
            '- One-inch cores and 7 cc boxes fit up to coil #3 (2.7 T), the maximum used at LAMP. Coil #4 is only for vials of 11 mm.'
            '- Goethite and part of the hematite are not saturated at 2.7 T.'
            '- Source: ASC Scientific website.'
            ''
            'Specifications and sources: docs/LAMP_EQUIPMENT.md.'
            };
    case 'quickguide'
        txt = {
            'USER QUICK GUIDE'
            '================'
            ''
            'Purpose of the app'
            '- LAMP_M3E (Magnetic Minerals Mixtures Explorer) is a forward teaching and experiment-planning tool for sediment and rock magnetic characterization.'
            '- It helps users explore how mineral mixtures, grain size, magnetic components, shape and experiment settings affect LAMP-style magnetic measurements.'
            '- It does not fit measured data. A good model response is a hypothesis that must be checked with real experiments.'
            '- Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.'
            '- Version 6.6.0. The full history is in CHANGELOG.txt. Authorship, license and how to cite: Help > Credits.'
            ''
            'Basic workflow inside the GUI'
            '1. Optionally choose a built-in preset as an initial sediment/mineral hypothesis. Presets include marine, glacial, glacimarine, hemipelagic and pelagic examples.'
            '2. Choose an abundance basis in the left panel. Default: Magnetic fraction %.'
            '   - Rows 1-7 (magnetite ... pyrrhotite): relative MASS % of the magnetic minerals; they sum to 100.'
            '   - Rows 8-9 (paramagnetic silicate, quartz/calcite): mass split of the non-magnetic matrix; they sum to 100.'
            '   - Conc. (mass %): magnetic minerals as % of the whole sample, or tick Unknown. With Unknown the model holds only the'
            '     magnetic minerals: ratios, coercivities and temperatures are unchanged, absolute values are per kg of magnetic minerals.'
            '   - Measured chi: type a mass susceptibility (m3/kg, MS2 LF) or press Use MS2B chi, then Estimate conc. The app solves'
            '     chi = c*chi(magnetic fraction) + (1-c)*chi(matrix) for c, which is exact because mass susceptibilities add by mass.'
            '   - Relative model %, Volume % and Mass % (whole sample) remain for older scenarios; switching basis converts the table through mass %.'
            '3. Edit the Mineral Mixture Table. After changing a number, press ENTER so the value is registered and kept fixed during normalization.'
            '4. Press Normalize table. Edited values are treated as fixed percentages; the remaining rows/components are scaled to complete 100%.'
            '5. Press Apply mixture. Only then are the model state, plots, results boxes and exports updated from the pending table.'
            '6. Use Tab 0 Grain size to check whether the mixture, size spread and soft domain-boundary assumptions look reasonable.'
            '7. Inspect the experiment tabs from fast/non-destructive screening toward more specific and destructive tests.'
            '8. Use Save mixture for table-only mixtures, Save scenario file for a full session, and Export all for a reproducible output folder.'
            ''
            'How to read the plots'
            '- Curves are model outputs. Only Tab 1 can overlay measured data (Bartington MS2B).'
            '- Most y axes are relative or normalized. Check labels, results boxes and exported metadata before interpreting magnitudes.'
            '- Absolute values: Tabs 1, 4 and 5 report chi (m3/kg), Ms, Mrs and SIRM (Am2/kg). In the Magnetic fraction % basis they are per kg of sample when the concentration is known or estimated from chi, and per kg of magnetic minerals when it is Unknown (the results boxes say which). Presets fill only the relative composition; their concentration is whatever you set.'
            '- Tab 0 table: each magnetic mineral''s share of the magnetic MASS next to its share of chi, Ms and SIRM. Remanence experiments (IRM unmixing, S-ratio, Lowrie) measure the signal shares, not the mass shares: e.g. magnetite at 14 % of the magnetic mass can carry about 95 % of the SIRM when the rest is hematite.'
            '- Reference temperature or domain-boundary markers are guides, not automatic mineral identifications.'
            '- Smoothed derivative curves are visualization aids based on the selected treatment steps; they do not add information beyond the modeled or measured points.'
            ''
            'Student exercise: hysteresis (Tab 4, about 15 minutes)'
            '1. Set the table to 100 % magnetite, size 80 nm, all in the SD column. Press Apply mixture. The Day point is near Hcr/Hc 1.2,'
            '   Mrs/Ms 0.5.'
            '2. Move the row to the MD column and set the size to 5000 nm. The loop closes; the point moves to the bottom right (~4.7, 0.02).'
            '3. Set the size back to 80 nm and split the row 30 % SD, 70 % MD. The point (~1.9, 0.18) falls in the PSD field although there'
            '   are no PSD grains. This is why one Day-plot point cannot prove a grain size.'
            '4. Choose the Mass % basis: 0.05 % magnetite, 0.3 % hematite, 40 % paramagnetic silicate, the rest quartz/calcite. Remove the hematite:'
            '   Ms falls only ~3 %, but HIRM (Tab 5) falls more than 3 times. Hematite hides in Ms and shows in HIRM.'
            ''
            'Efficient first-pass use'
            '- Start with Tab 1 chi(f), Tab 2 chi(H), Tab 3 AMS and Tab 0 Grain size to understand concentration, SP behavior, nonlinearity, fabric and size assumptions.'
            '- Use Tabs 5-7 when the main question is remanence carriers and coercivity behavior.'
            '- Use Tabs 8-11 when mineral identification or unblocking/thermal stability is needed, but remember that heating can alter samples.'
            '- Use Tab 12 FORC as a conceptual guide; it does not read measured FORC data.'
            ''
            'Common interpretation cautions'
            '- High chi_fd suggests SP or near-SP relaxing grains, commonly fine ferrimagnetic particles, but it does not identify the mineral by itself.'
            '- High ARM efficiency usually points to fine stable SD/small PSD ferrimagnetic remanence carriers.'
            '- Incomplete IRM saturation or high hard-axis Lowrie residuals suggest hard coercivity carriers, but hematite/goethite/sulfide/alteration hypotheses need cross-checks.'
            '- PSD-like Day-plot positions can be produced by mixtures, vortex states, interactions or oxidation; do not use a Day point as a unique grain-size solution.'
            '- The Day point is self-consistent (Hc, Mrs/Ms and Hcr from the same coercivity distributions as Tab 5), so pure SD, PSD and MD magnetite fall in the expected regions and SD+MD mixtures follow a mixing trend (Dunlop 2002).'
            '- Tab 8: set "Plateau hold (min)" to your TD-48 plateau (LAMP: 45-60 min). M/M0 starts at 1 at the unheated 20 C step. Hold-time effects are large only for fine grains, because blocking temperature depends on the logarithm of time.'
            ''
            'Recommended saving/export practice'
            '- Save a scenario before changing many controls.'
            '- Export all when you want a reproducible record of curves, scalar results, warnings, metadata and session summary.'
            '- Keep the exported folder together with the saved scenario file when sharing results with students or collaborators.'
            };
    case 'workflow'
        txt = {
            'INFORMATION-DRIVEN LAMP WORKFLOW'
            '================================'
            ''
            'Goal'
            '- Characterize the magnetic mineralogy and magnetic properties of sediments, sedimentary facies and, where relevant, rock types.'
            '- Use the least destructive and most information-efficient experiments first.'
            '- Separate experiments that mostly characterize magnetic mineralogy from those that mostly characterize magnetic properties and remanence behavior.'
            ''
            'SECTION A - Non-destructive screening: preserve the sample and identify priorities'
            'A1. Document sample metadata'
            '- Record core/sample code, depth in cm for sediment cores, lithology/facies, wet/dry state, mass, volume, container geometry and orientation.'
            '- This step supports mass-normalized or volume-normalized interpretation and downcore plots.'
            'A2. Bulk low-field susceptibility chi'
            '- Equipment: Bartington MS2 and/or AGICO KLY-5.'
            '- Efficient purpose: rapid magnetic concentration screening; select representative facies or anomalous depths.'
            '- Main information: concentration proxy and broad magnetic contrast among facies.'
            'A3. Frequency-dependent susceptibility chi_fd'
            '- Equipment: Bartington MS2B LF/HF; KLY-5 1220 Hz as an intermediate-frequency reference.'
            '- Efficient purpose: screen for SP/near-SP relaxing grains.'
            '- Mineralogy focus: fine ferrimagnetic grains are likely, but mineral ID needs IRM, thermal or low-T checks.'
            'A4. Field-dependent low-field susceptibility chi(H)'
            '- Equipment: AGICO KLY-5.'
            '- Efficient purpose: test whether low-field chi is linear over the bridge field range.'
            '- Property focus: nonlinearity, SP/ferrimagnetic response, possible domain-wall effects; not a unique mineral diagnosis.'
            'A5. AMS / magnetic fabric'
            '- Equipment: AGICO KLY-5 AMS protocol.'
            '- Efficient purpose: characterize magnetic fabric, anisotropy, compaction/depositional fabric and orientation effects.'
            '- Property/facies focus: fabric intensity and shape; interpret with lithology and sedimentary structures.'
            ''
            'SECTION B - Remanence and coercivity: mostly remanence-altering but highly diagnostic'
            'B1. NRM measurement before any remanence-altering treatment'
            '- Equipment: AGICO JR-6.'
            '- Efficient purpose: preserve the natural remanence baseline before ARM, IRM, AF or thermal treatment.'
            '- Property focus: initial remanence intensity and direction (not modeled here).'
            'B2. ARM / pARM proxy'
            '- Equipment: AGICO LDA5/PAM1 plus JR-6.'
            '- Efficient purpose: detect fine stable SD/small PSD ferrimagnetic remanence carriers.'
            '- Property focus: remanence efficiency and coercivity windows; especially useful after chi_fd screening.'
            'B3. IRM acquisition and backfield'
            '- Equipment: ASC IM-10-30 plus JR-6, or suitable VFTB procedures.'
            '- Efficient purpose: separate soft, intermediate and hard coercivity components; estimate S-ratio, HIRM and Hcr.'
            '- Definitions (Roberts et al. 2020): S-ratio = -IRM(-300 mT)/SIRM; HIRM = (SIRM + IRM(-300 mT))/2, with IRM(-300 mT) negative for soft remanence. Record the maximum pulse field used as SIRM.'
            '- Mineralogy focus: soft saturation supports magnetite/titanomagnetite-like phases; unsaturated hard components suggest hematite/goethite or other high-coercivity phases.'
            'B4. Hysteresis loop and high-field slope'
            '- Equipment: MAG Instruments VFTB.'
            '- Efficient purpose: estimate Ms, Mrs, Hc, high-field susceptibility and Day-style proxy behavior.'
            '- Take Hcr from a backfield measured after the same maximum field as the loop (Fabian & von Dobeneck 1997; Day et al. 1977). With hematite/goethite present a 1 T loop is not saturating; compare with the IM-10-30 backfield.'
            '- Property focus: coercivity, remanence efficiency, induced background and mixture/domain-state ambiguity.'
            'B5. AF demagnetization of NRM, ARM or IRM'
            '- Equipment: AGICO LDA5 plus JR-6.'
            '- Efficient purpose: assess remanence stability and removal intervals.'
            '- Property focus: coercivity-dependent stability; persistent high-AF remanence suggests need for thermal/Lowrie checks.'
            ''
            'SECTION C - Thermal and mineral-identification tests: destructive or alteration-prone'
            'C1. Thermal demagnetization'
            '- Equipment: ASC TD48-SC plus JR-6.'
            '- Efficient purpose: identify unblocking-temperature intervals and thermally stable remanence components.'
            '- Protocol note: report the plateau time (LAMP 45-60 min). Unblocking temperatures depend on it logarithmically (Pullaiah et al. 1975); the ramp contributes negligibly (Berndt et al. 2021).'
            '- Mineralogy focus: loss near 250-350 deg C may indicate sulfides/goethite/alteration-prone phases; survival near or above magnetite range may indicate high-temperature carriers.'
            '- Sample impact: remanence-altering and potentially destructive; use planned specimens or aliquots.'
            'C2. Lowrie three-axis IRM'
            '- Equipment: IM-10-30, TD48-SC and JR-6.'
            '- Efficient purpose: combine coercivity class and unblocking behavior in one diagnostic experiment.'
            '- Model note: Tab 11 uses the Tab 8 thermal kernel and plateau time, normalized by the three-axis IRM at 20 C.'
            '- Mineralogy focus: separates soft/intermediate/hard coercivity components and tracks their thermal survival.'
            '- Sample impact: strong overprinting plus thermal demag; use a separate specimen/aliquot.'
            'C3. High-temperature chi(T)'
            '- Equipment: KLY-5 with CS4.'
            '- Efficient purpose: Curie/Neel-style transitions, Hopkinson behavior and heating/cooling irreversibility.'
            '- Mineralogy focus: useful for magnetite/titanomagnetite, hematite and alteration checks.'
            '- Sample impact: destructive/sacrificial powder aliquot recommended.'
            'C4. VFTB M(T)'
            '- Equipment: MAG Instruments VFTB, electromagnet configuration at LAMP.'
            '- Efficient purpose: thermomagnetic magnetization changes in a finite DC field; complements chi(T).' 
            '- Mineralogy focus: ferrimagnetic transitions and alteration behavior; interpret with chi(T), IRM and hysteresis.'
            'C5. Low-temperature chi(T) or M(T)'
            '- Equipment: KLY-5 with CS-L; VFTB with liquid nitrogen.'
            '- Efficient purpose: Verwey-like and Morin-like anomalies, oxidation/substitution checks and low-T magnetic behavior.'
            '- Mineralogy focus: preserved magnetite, hematite behavior and low-temperature transition diagnostics.'
            ''
            'SECTION D - Advanced experiments and core data'
            'D1. FORC'
            '- Equipment: LAMP VFTB, FORC mode.'
            '- Tab 12 is a conceptual FORC-style map; it does not process measured FORC data.'
            '- Main use: domain-state and interaction hypotheses; valuable when Day plot, ARM/IRM and hysteresis are ambiguous.'
            'D2. Sediment-core workflow'
            '- For sediment cores, use CoreID, Depth_cm, SampleID, SubsampleID, AliquotID, ExperimentType and Instrument metadata.'
            '- First interpret single samples, then plot derived parameters versus depth to link magnetic properties to facies or rock types.'
            ''
            'Efficient experiment-order summary'
            '- Broadest and least destructive: metadata -> bulk chi -> chi_fd -> chi(H) -> AMS.'
            '- Best next remanence constraints: NRM -> ARM/pARM -> IRM/backfield -> hysteresis -> AF demag.'
            '- Best mineral-ID and stability constraints: thermal demag -> Lowrie -> chi(T) -> M(T) -> low-T tests.'
            '- Use FORC or external/specialized measurements when interactions, vortex/PSD behavior, biogenic magnetite or ambiguous mixtures are central.'
            ''
            'Decision examples'
            '- High chi_fd but weak ARM: likely unblocked SP/near-SP susceptibility contribution; check IRM and thermal/low-T behavior.'
            '- Strong ARM with modest chi_fd: fine stable SD/small PSD ferrimagnetic remanence carrier likely; compare with IRM and AF demag.'
            '- IRM not saturated by maximum field: hard coercivity carrier possible; use Lowrie, thermal demag, chi(T) or M(T).'
            '- Strong AMS: check whether fabric/orientation may influence scalar susceptibility and remanence acquisition.'
            '- Heating/cooling irreversibility in chi(T) or M(T): interpret transition temperatures cautiously because mineralogy changed during heating.'
            };
    case 'dataarchitecture'
        txt = {
            'WORKSPACE AND MEASURED DATA'
            '==========================='
            ''
            'Left control tabs'
            '- Model: mineral-mixture and experiment-planning controls.'
            '- Workspace: external workspace root plus user, project and session management.'
            '- Data: equipment/experiment selection and import with column mapping.'
            ''
            'Workspace hierarchy'
            '- User, project and session names preserve the entered display text.'
            '- Safe folder keys and immutable USR/PRJ/SES identifiers are stored separately.'
            '- Project registries preserve location, sample, subsample, aliquot, depth, facies and treatment metadata.'
            ''
            'Data preservation levels'
            '- raw/: unchanged copies of original laboratory files.'
            '- standardized/: validated long-format LAMP measurement tables.'
            '- derived/: replicate statistics, chi_fd%, model residuals, fits and QC summaries.'
            ''
            'Column mapping design'
            '- An importer first proposes columns using aliases, patterns, units and data-type checks.'
            '- The user reviews every proposed mapping in dropdown cells before import.'
            '- Mapping profiles can be saved and reused for recurring instrument formats.'
            ''
            'What works in this version'
            '- Workspace creation/loading, session folder tree, metadata JSON files and append-only logs are active.'
            '- Location and sample/subsample/aliquot registries can be created, reviewed and updated from Workspace subtabs.'
            '- Registry files from earlier versions are updated by adding the missing ID columns; no record is deleted.'
            '- CSV/Excel files can be inspected, headers auto-detected and mappings corrected through dropdowns or multi-column selection.'
            '- Mapping profiles and empty session DatasetRegistry/ImportProfileRegistry schemas are active.'
            '- Experiment raw-data folders can be opened from the Data tab.'
            '- Bartington MS2B chi_frequency files can be committed after mapping review.'
            '- Original files are copied unchanged into raw/MS2B/chi_frequency.'
            '- Standardized long and derived summary CSVs are written with dataset/manifest registration.'
            '- Tab 1 overlays LF/HF means with SD error bars and optional raw replicates.'
            '- For other instruments, only header inspection and mapping profiles are available.'
            ''
            'Under development'
            '- Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.'
            ''
            'Bartington MS2B importer'
            '- Bartington MS2B chi(f): variable LF/HF replicate groups, mean, SD, SE, chi_fd absolute and chi_fd%, paired-covariance support and QC flags.'
            };
    case 'references'
        txt = {
            'REFERENCE LIST'
            '=============='
            ''
            'Peer-reviewed sources used by the physics kernels:'
            ''
            'Bean, C. P., & Livingston, J. D. (1959). Superparamagnetism. Journal of Applied Physics, 30(4), S120-S129. DOI/link: https://doi.org/10.1063/1.2185850'
            'Berndt, T. A., Chang, L., Paterson, G. A., & Cao, C. (2021). Experimental test of the cooling rate effect on blocking temperatures in stepwise thermal demagnetization. Geophysical Journal International, 224(2), 1116-1126. DOI/link: https://doi.org/10.1093/gji/ggaa514   [eq. 3 effective time of a temperature ramp; used to show that the TD-48 ramp and cooling are negligible against the plateau]'
            'Bishop, S., & Egli, R. (2011). Discovery prospects for a supernova signature of biogenic origin. Icarus, 212(2), 960-962. Preprint: https://arxiv.org/abs/1010.5109   [chiARM/IRM limits for dispersed SD and primary grains]'
            'Bloch, F. (1930). Zur Theorie des Ferromagnetismus. Zeitschrift fuer Physik, 61, 206-219. DOI/link: https://doi.org/10.1007/BF01339661   [used by modelMT for Ms(T) = Ms(0)(1-T/Tc)^beta]'
            'Bocquet, S., Pollard, R. J., & Cashion, J. D. (1992). Dynamic magnetic phenomena in fine-particle goethite. Physical Review B, 46, 11657-11664. DOI/link: https://doi.org/10.1103/PhysRevB.46.11657   [smaller SP volumes from Mossbauer data; caveat to the goethite Keff]'
            'Chang, L., Roberts, A. P., Tang, Y., Rainford, B. D., Muxworthy, A. R., & Chen, Q. (2008). Fundamental magnetic parameters from pure synthetic greigite (Fe3S4). Journal of Geophysical Research, 113, B06104. DOI/link: https://doi.org/10.1029/2007JB005502   [greigite Ms 59 Am2/kg]'
            'Clark, D. A. (2016). Field-dependent susceptibility of rocks and ores: Implications for magnetic petrophysics and magnetic modelling. ASEG Extended Abstracts, 2016, 1-9. DOI/link: https://doi.org/10.1071/ASEG2016ab233   [kHd values per mineral used to calibrate the Rayleigh kernel]'
            'Cych, B., Paterson, G. A., Nagy, L., Williams, W., & Moskowitz, B. (2024). Magnetic domain states and critical sizes in the titanomagnetite series. Journal of Geophysical Research: Solid Earth, 129(6), e2024JB028805. DOI/link: https://doi.org/10.1029/2024JB028805   [Ms of TM60; SD limits vary non-linearly with x]'
            'Day, R., Fuller, M. D., & Schmidt, V. A. (1977). Hysteresis properties of titanomagnetites: Grain-size and compositional dependence. Physics of the Earth and Planetary Interiors, 13(4), 260-267. DOI/link: https://doi.org/10.1016/0031-9201(77)90108-X   [Day plot; domain-state trends used to check the loop calibration]'
            'Dearing, J. A. (1999). Environmental magnetic susceptibility: Using the Bartington MS2 system (2nd ed.). Chi Publishing. [Manual, not peer-reviewed; used only as a compilation of published chi values (Table 2.2) for titanomagnetite, maghemite, hematite, goethite, silicates, quartz and calcite, and SP magnetite chi]'
            'Dearing, J. A., Dann, R. J. L., Hay, K., Lees, J. A., Loveland, P. J., Maher, B. A., & O''Grady, K. (1996). Frequency-dependent susceptibility measurements of environmental materials. Geophysical Journal International, 124(1), 228-240. DOI/link: https://doi.org/10.1111/j.1365-246X.1996.tb06366.x   [chi_fd of SP assemblages]'
            'Dekkers, M. J. (1988). Magnetic properties of natural pyrrhotite Part I: Behaviour of initial susceptibility and saturation-magnetization-related rock-magnetic parameters in a grain-size dependent framework. Physics of the Earth and Planetary Interiors, 52, 376-393. DOI/link: https://doi.org/10.1016/0031-9201(88)90129-X   [pyrrhotite Ms, chi, Mrs/Ms, B1/2 vs grain size]'
            'Dunlop, D. J. (2002). Theory and application of the Day plot (Mrs/Ms versus Hcr/Hc): 1. Theoretical curves and tests using titanomagnetite data. Journal of Geophysical Research: Solid Earth, 107(B3), 2056. DOI/link: https://doi.org/10.1029/2001JB000486   [Day-plot limits in Tab 4; size-dependent Hc mixing curves used for the grain-size law of coercivity; SD+MD mixing trend used to check the loop]'
            'Dunlop, D. J. (2021). Magnetic hysteresis of magnetite, pyrrhotite and hematite at high temperature. Geophysical Journal International, 225(1), 1-14. DOI/link: https://doi.org/10.1093/gji/ggaa569   [Ms of magnetite, hematite, pyrrhotite; Table 1 Hc and Mrs/Ms of magnetite vs grain size used for the domain factors]'
            'Dunlop, D. J., & Ozdemir, O. (1997). Rock magnetism: Fundamentals and frontiers. Cambridge University Press. DOI/link: https://doi.org/10.1017/CBO9780511612794   [used throughout as the primary rock-magnetism reference; chapter 6 SD-PSD-MD Hc(d) curves anchor the grain-size law]'
            'Egli, R. (2004). Characterization of individual rock magnetic components by analysis of remanence curves, 1. Unmixing natural sediments. Studia Geophysica et Geodaetica, 48, 391-446. DOI/link: https://doi.org/10.1023/B:SGEG.0000020839.45304.6d   [median fields and dispersions of biogenic, detrital and pedogenic magnetite components; Bhalf and DP]'
            'Egli, R. (2009). Magnetic susceptibility measurements as a function of temperature and frequency I: Inversion theory. Geophysical Journal International, 177(2), 395-420. DOI/link: https://doi.org/10.1111/j.1365-246X.2009.04081.x   [chi(f) of SP assemblages; blocked/unblocked ratio kT/KV]'
            'Egli, R. (2013). VARIFORC: An optimized protocol for calculating non-regular first-order reversal curve (FORC) diagrams. Global and Planetary Change, 110, 302-320. DOI/link: https://doi.org/10.1016/j.gloplacha.2013.08.003'
            'Fabian, K., & von Dobeneck, T. (1997). Isothermal magnetization of samples with stable Preisach function: A survey of hysteresis, remanence, and rock magnetic parameters. Journal of Geophysical Research, 102(B8), 17659-17677. DOI/link: https://doi.org/10.1029/97JB01051   [irreversible + reversible decomposition used by the self-consistent loop]'
            'Ferre, E. C. (2002). Theoretical models of intermediate and inverse AMS fabrics. Geophysical Research Letters, 29(7), 1127. DOI/link: https://doi.org/10.1029/2001GL014367   [MD normal / SD inverse fabrics and intermediate mixing used by the AMS kernel]'
            'Guyodo, Y., Mostrom, A., Penn, R. L., & Banerjee, S. K. (2003). From nanodots to nanorods: Oriented aggregation and magnetic evolution of nanocrystalline goethite. Geophysical Research Letters, 30(10), 1512. DOI/link: https://doi.org/10.1029/2003GL017021   [enhanced moments of few-nm goethite]'
            'Harrison, R. J., & Feinberg, J. M. (2008). FORCinel: An improved algorithm for calculating first-order reversal curve distributions using locally weighted regression smoothing. Geochemistry, Geophysics, Geosystems, 9, Q05016. DOI/link: https://doi.org/10.1029/2008GC001987'
            'Heider, F., Dunlop, D. J., & Sugiura, N. (1987). Magnetic properties of hydrothermally recrystallized magnetite crystals. Science, 236(4806), 1287-1290. DOI/link: https://doi.org/10.1126/science.236.4806.1287   [Hc power law with grain size, 0.1 um - 1 mm]'
            'Heider, F., Zitzelsberger, A., & Fabian, K. (1996). Magnetic susceptibility and remanent coercive force in grown magnetite crystals from 0.1 um to 6 mm. Physics of the Earth and Planetary Interiors, 93, 239-256. DOI/link: https://doi.org/10.1016/0031-9201(95)03071-9   [magnetite chi roughly independent of grain size, as summarized by Dearing 1999]'
            'Hrouda, F. (2011). Models of frequency-dependent susceptibility of rocks and soils revisited and broadened. Geophysical Journal International, 187(3), 1259-1269. DOI/link: https://doi.org/10.1111/j.1365-246X.2011.05227.x'
            'Hrouda, F., Chlupacova, M., & Mrazova, S. (2006). Low-field variation of magnetic susceptibility as a tool for magnetic mineralogy of rocks. Physics of the Earth and Planetary Interiors, 154(3-4), 323-336. DOI/link: https://doi.org/10.1016/j.pepi.2005.09.013   [kHd definition; pyrrhotite variation up to ~150 %]'
            'Jackson, M., & Bowles, J. (2018). Malleable Curie temperatures of natural titanomagnetites: Occurrences, modes, and mechanisms. Journal of Geophysical Research: Solid Earth, 123(2), 921-940. DOI/link: https://doi.org/10.1002/2017JB015193   [Tc-composition relation and natural compositions]'
            'Jackson, M., Moskowitz, B., Rosenbaum, J., & Kissel, C. (1998). Field-dependence of AC susceptibility in titanomagnetites. Earth and Planetary Science Letters, 157(3-4), 129-139. DOI/link: https://doi.org/10.1016/S0012-821X(98)00032-6   [Rayleigh onset 10-100 A/m; field dependence ~0 for TM0, maximum near TM60]'
            'Jelinek, V. (1981). Characterization of the magnetic fabric of rocks. Tectonophysics, 79(3-4), T63-T67. DOI/link: https://doi.org/10.1016/0040-1951(81)90110-4'
            'Jiang, Z., Liu, Q., Dekkers, M. J., Colombo, C., Yu, Y., Barron, V., & Torrent, J. (2014). Ferro and antiferromagnetism of ultrafine-grained hematite. Geochemistry, Geophysics, Geosystems, 15(6), 2699-2712. DOI/link: https://doi.org/10.1002/2014GC005377   [SP/SD threshold 27.5 nm (pure) and 17.2 nm (Al-hematite) used for SP hematite and its Keff]'
            'Jiang, Z., Song, H., Roberts, A. P., Barron, V., Torrent, J., Dekkers, M. J., Li, S., Zhang, Y., Zhang, J., Zhou, L., Chen, Y., & Liu, Q. (2026). Minimum grain size limit for paleomagnetically stable goethite. Journal of Geophysical Research: Solid Earth, 131(5), e2025JB033286. DOI/link: https://doi.org/10.1029/2025JB033286   [goethite SP/SD size; values read from the abstract]'
            'Jiles, D. C., & Atherton, D. L. (1986). Theory of ferromagnetic hysteresis. Journal of Magnetism and Magnetic Materials, 61(1-2), 48-60. DOI/link: https://doi.org/10.1016/0304-8853(86)90066-1'
            'Kent, D. V., & Miller, J. D. (1987). Redbeds and thermoviscous magnetization theory. Geophysical Research Letters, 14(4), 327-330. DOI/link: https://doi.org/10.1029/GL014i004p00327   [source for the Pullaiah et al. (1975) anisotropy exponents n = 2 (magnetite) and n = 4 (hematite) used by blockingTemperatureKT; also notes the Pullaiah model is strictly single-domain, hence the MD exception]'
            'King, J. W., Banerjee, S. K., Marvin, J., & Ozdemir, O. (1982). A comparison of different magnetic methods for determining the relative grain size of magnetite in natural materials: Some results from lake sediments. Earth and Planetary Science Letters, 59(2), 404-419. DOI/link: https://doi.org/10.1016/0012-821X(82)90142-X'
            'Kruiver, P. P., Dekkers, M. J., & Heslop, D. (2001). Quantification of magnetic coercivity components by the analysis of acquisition curves of isothermal remanent magnetisation. Earth and Planetary Science Letters, 189(3-4), 269-276. DOI/link: https://doi.org/10.1016/S0012-821X(01)00367-3   [used by modelIRM and modelAF as the shared CLG coercivity distribution; red-bed hematite 417 mT / DP 0.44 and goethite 1.8-6.3 T used for the calibration]'
            'Lattard, D., Engelmann, R., Kontny, A., & Sauerzapf, U. (2006). Curie temperatures of synthetic titanomagnetites in the Fe-Ti-O system: Effects of composition, crystal chemistry, and thermomagnetic methods. Journal of Geophysical Research, 111, B12S28. DOI/link: https://doi.org/10.1029/2006JB004591   [Tc-composition relation]'
            'Liu, Q., Roberts, A. P., Larrasoana, J. C., Banerjee, S. K., Guyodo, Y., Tauxe, L., & Oldfield, F. (2012). Environmental magnetism: Principles and applications. Reviews of Geophysics, 50, RG4002. DOI/link: https://doi.org/10.1029/2012RG000393'
            'Lowrie, W. (1990). Identification of ferromagnetic minerals in a rock by coercivity and unblocking temperature properties. Geophysical Research Letters, 17(2), 159-162. DOI/link: https://doi.org/10.1029/GL017i002p00159'
            'Lowrie, W., & Fuller, M. (1971). On the alternating field demagnetization characteristics of multidomain thermoremanent magnetization in magnetite. Journal of Geophysical Research, 76, 6339-6349. DOI/link: https://doi.org/10.1029/JB076i026p06339   [AF demag principle; used with the shared CLG survival function]'
            'Maher, B. A. (1988). Magnetic properties of some synthetic sub-micron magnetites. Geophysical Journal International, 94(1), 83-96. DOI/link: https://doi.org/10.1111/j.1365-246X.1988.tb03429.x'
            'Martin-Hernandez, F., & Hirt, A. M. (2003). The anisotropy of magnetic susceptibility in biotite, muscovite and chlorite single crystals. Tectonophysics, 367(1-2), 13-28. DOI/link: https://doi.org/10.1016/S0040-1951(03)00127-6   [oblate paramagnetic phyllosilicate subfabric, c-axis = k3]'
            'Maxbauer, D. P., Feinberg, J. M., & Fox, D. L. (2016). MAX UnMix: A web application for unmixing magnetic coercivity distributions. Computers & Geosciences, 95, 140-145. DOI/link: https://doi.org/10.1016/j.cageo.2016.07.009'
            'Morin, F. J. (1950). Magnetic susceptibility of alpha-Fe2O3 and alpha-Fe2O3 with added titanium. Physical Review, 78(6), 819-820. DOI/link: https://doi.org/10.1103/PhysRev.78.819.2'
            'Neel, L. (1949). Theorie du trainage magnetique des ferromagnetiques en grains fins avec applications aux terres cuites. Annales de Geophysique, 5, 99-136. [Reprinted in Kondorsky & Shur (eds.) 1964; also discussed in Dunlop & Ozdemir 1997, ch. 8]   [original single-domain Neel-Brown relaxation law tau = tau0 exp(K_eff V/kBT)]'
            'Ozdemir, O. (2000). Coercive force of single crystals of magnetite at low temperatures. Geophysical Journal International, 141(2), 351-356. DOI/link: https://doi.org/10.1046/j.1365-246x.2000.00081.x   [drop of the magnetization at the Verwey transition in 0.4 T]'
            'Ozdemir, O., & Dunlop, D. J. (1996). Thermoremanence and Neel temperature of goethite. Geophysical Research Letters, 23(9), 921-924. DOI/link: https://doi.org/10.1029/96GL00904   [T_N = 120 +/- 2 deg C; goethite unblocking ceiling]'
            'Ozdemir, O., & Dunlop, D. J. (2014). Hysteresis and coercivity of hematite. Journal of Geophysical Research: Solid Earth, 119, 2582-2594. DOI/link: https://doi.org/10.1002/2013JB010739   [hematite Mrs/Ms 0.5-0.7 and Hcr/Hc 1.45-1.62 for fine grains; hematite Mrs/Ms and Bhalf]'
            'Pike, C. R., Roberts, A. P., & Verosub, K. L. (1999). Characterizing interactions in fine magnetic particle systems using first order reversal curves. Journal of Applied Physics, 85(9), 6660-6667. DOI/link: https://doi.org/10.1063/1.370176'
            'Pullaiah, G., Irving, E., Buchan, K. L., & Dunlop, D. J. (1975). Magnetization changes caused by burial and uplift. Earth and Planetary Science Letters, 28(2), 133-143. DOI/link: https://doi.org/10.1016/0012-821X(75)90221-6   [defines the lab-vs-geologic blocking-temperature nomogram with temperature-dependent anisotropy; implemented in blockingTemperatureKT and used by the shared thermal kernel of Tabs 8 and 11]'
            'Roberts, A. P., Almeida, T. P., Church, N. S., Harrison, R. J., Heslop, D., Li, Y., Li, J., Muxworthy, A. R., Williams, W., & Zhao, X. (2017). Resolving the origin of pseudo-single-domain magnetic behavior. Journal of Geophysical Research: Solid Earth, 122(12), 9534-9558. DOI/link: https://doi.org/10.1002/2017JB014860'
            'Roberts, A. P., Chang, L., Rowan, C. J., Horng, C.-S., & Florindo, F. (2011). Magnetic properties of sedimentary greigite (Fe3S4): An update. Reviews of Geophysics, 49, RG1002. DOI/link: https://doi.org/10.1029/2010RG000336   [greigite chi and coercivity]'
            'Roberts, A. P., Pike, C. R., & Verosub, K. L. (2000). First-order reversal curve diagrams: A new tool for characterizing the magnetic properties of natural samples. Journal of Geophysical Research: Solid Earth, 105(B12), 28461-28475. DOI/link: https://doi.org/10.1029/2000JB900326'
            'Roberts, A. P., Tauxe, L., Heslop, D., Zhao, X., & Jiang, Z. (2018). A critical appraisal of the "Day" diagram. Journal of Geophysical Research: Solid Earth, 123(4), 2618-2644. DOI/link: https://doi.org/10.1002/2017JB015247   [Day et al. (1977) limits used in Tab 4; list of reasons Day-plot points are non-unique]'
            'Roberts, A. P., Zhao, X., Heslop, D., Abrajevitch, A., Chen, Y.-H., Hu, P., Jiang, Z., Liu, Q., & Pillans, B. J. (2020). Hematite (alpha-Fe2O3) quantification in sedimentary magnetism: Limitations of existing proxies and ways forward. Geoscience Letters, 7, 8. DOI/link: https://doi.org/10.1186/s40562-020-00157-5   [S-ratio and HIRM definitions (eqs 1 and 3)]'
            'Robertson, D. J., & France, D. E. (1994). Discrimination of remanence-carrying minerals in mixtures, using isothermal remanent magnetisation acquisition curves. Physics of the Earth and Planetary Interiors, 82, 223-234. DOI/link: https://doi.org/10.1016/0031-9201(94)90074-4   [used alongside Kruiver et al. 2001 for the CLG coercivity distribution shared by IRM and AF]'
            'Rochette, P., Mathe, P.-E., Esteban, L., Rakoto, H., Bouchez, J.-L., Liu, Q., & Torrent, J. (2005). Non-saturation of the defect moment of goethite and fine-grained hematite up to 57 Teslas. Geophysical Research Letters, 32, L22309. DOI/link: https://doi.org/10.1029/2005GL024196   [goethite does not saturate; basis for the goethite Mrs/Ms assumption]'
            'Stoner, E. C., & Wohlfarth, E. P. (1948). A mechanism of magnetic hysteresis in heterogeneous alloys. Philosophical Transactions of the Royal Society A, 240(826), 599-642. DOI/link: https://doi.org/10.1098/rsta.1948.0007   [Mrs/Ms = 0.5 for randomly oriented uniaxial SD grains; sets Mrs/Ms of SD grains in the loop]'
            'Tauxe, L. (2010). Essentials of paleomagnetism. University of California Press. DOI/link: https://doi.org/10.1525/9780520946378'
            'Verwey, E. J. W. (1939). Electronic conduction of magnetite (Fe3O4) and its transition point at low temperatures. Nature, 144, 327-328. DOI/link: https://doi.org/10.1038/144327b0'
            'Wohlfarth, E. P. (1958). Relations between different modes of acquisition of the remanent magnetization of ferromagnetic particles. Journal of Applied Physics, 29(3), 595-596. DOI/link: https://doi.org/10.1063/1.1723232   [Hcr/Hc = 1.09 for identical SD grains, larger for distributions; anchor of the loop calibration]'
            'Zhang, Q., Roberts, A. P., Ge, S., Liu, Y., Liu, J., Liu, S., Tang, X., Wang, H., Wang, D., Li, J., & Liu, Q. (2022). Interpretation of anhysteretic remanent magnetization carriers in magnetofossil-rich marine sediments. Journal of Geophysical Research: Solid Earth, 127(11), e2022JB024432. DOI/link: https://doi.org/10.1029/2022JB024432   [largest chiARM/IRM of biogenic components ~5 mm/A]'
            ''
            'Laboratory information (unpublished):'
            ''
            'LAMP, Universidad de Chile (2026). TD-48 SC thermal demagnetization step profile: 15-25 min heating ramp, 45-60 min plateau, 10-15 min cooling (laboratory protocol).   [sets the default plateau time]'
            ''
            'Manufacturer documents:'
            ''
            'AGICO (2018). JR-6A / JR-6 Spinner Magnetometer for Measurements of Remanent Magnetization. User Manual v3.1, June 2018. https://www.ascscientific.com/wp-content/uploads/2018/07/jr6-man.pdf   [sensitivity at low speed]'
            'AGICO (2022). JR-6A / JR-6 Spinner Magnetometer for Measurements of Remanent Magnetization. User Manual v3.2, September 2022. https://agico.cz/downloads/documents/manuals/jr6-man.pdf'
            'ASC Scientific. TD-48SC / TD-48 Thermal Demagnetizer (web page). https://www.ascscientific.com/products/asc-model-td48-thermal-demagnetizer'
            'ASC Scientific. IM-10-30 Impulse Magnetizer (web page). https://ascscientific.com/products/asc-impulse-magnetizers'
            ''
            'Instrument manuals used for limits and ranges:'
            '- AGICO KLY5 User Manual v1.0.1 (KLY-5, CS4, CS-L)'
            '- AGICO LDA5/PAM1 User Manual v1.2.2'
            '- Bartington MS2 Operation Manual OM0408/49'
            '- Bartington MS2/MS3 brochure DS0020 (frequencies and field of the MS2B). https://gmw.com/wp-content/uploads/2023/04/MS2_MS3_DS0020.pdf'
            '- MAG Instruments VFTB User Manual v3'
            };
    case 'notes'
        txt = {
            'VERSION NOTES'
            '============='
            ''
            '6.6.0 (30 December 2026)'
            '- First public release, with the name LAMP_M3E (Magnetic Minerals Mixtures Explorer).'
            '- Help and tab texts revised. New Credits section. Unused functions removed.'
            '- M(T) starts at -180 deg C, as the VFTB with liquid nitrogen, and shows the whole Verwey transition. Its size depends on the field.'
            '- Instrument limits revised with the manuals of the LAMP equipment. IRM steps start at 3 mT.'
            '- The other calculations are the same as in 6.5.11.'
            ''
            '6.5 (30 November to 28 December 2026)'
            '- Mineral properties taken from published values; results also in absolute units.'
            '- Magnetic fraction % basis and estimate of the magnetic mineral concentration.'
            '- Superparamagnetic hematite and goethite; field-dependent susceptibility.'
            '- Lowrie test calculated as vectors; AMS calculated from each mineral and domain.'
            '- ARM in absolute units; titanomagnetite composition selector.'
            ''
            '6.4 (21 September to 30 November 2026)'
            '- Coercivity depends on grain size.'
            '- Blocking temperature depends on grain size and on the time at each step.'
            '- Hysteresis, Hc and Hcr calculated from the same distributions as IRM.'
            ''
            '6.3 (20 to 21 September 2026)'
            '- IRM and AF demagnetization share one coercivity distribution.'
            '- Cooling derivative of chi(T); adjustable smoothing.'
            ''
            '6.0 to 6.2 (24 July 2026)'
            '- Workspaces, sample registries and import of Bartington MS2B data.'
            ''
            '5.0 to 5.20 (3 May to 24 July 2026)'
            '- Mineral library, grain-size distributions, presets and example files.'
            ''
            '4.x (30 April to 3 May 2026)'
            '- First tabbed version with the experiments of the LAMP laboratory.'
            ''
            'Full history: CHANGELOG.txt.'
            ''
            'Known limits'
            '- Modules to import and use laboratory data are under development. This version imports only Bartington MS2B dual-frequency files.'
            '- The model has not been calibrated with LAMP measurements.'
            '- Grains do not interact. FORC is a schematic drawing.'
            '- The shapes of chi(T) and M(T) curves are simplified; the transition temperatures are not.'
            '- See docs/MODEL_IMPLEMENTATION.md for all assumptions.'
            };
    case 'credits'
        txt = {
            'CREDITS AND HOW TO CITE'
            '======================='
            ''
            'LAMP_M3E - Magnetic Minerals Mixtures Explorer (M3E = M^3 E)'
            'Version 6.6.0 (30 December 2026)'
            ''
            'AUTHORSHIP'
            'Rodrigo A. Fernández conceived, designed and directed the project, manually wrote the initial code, and tested'
            'every version. The final version of the code, GUI implementation, and documentation were written and'
            'cross-checked with assistance from ChatGPT and Claude.'
            'Universidad de Chile'
            'https://orcid.org/0000-0003-4226-6010'
            ''
            'How to cite (APA 7)'
            'Fernández, R. A. (2026). LAMP_M3E: Magnetic Minerals Mixtures Explorer (Version 6.6.0) [Computer software].'
            '  Zenodo. https://doi.org/10.5281/zenodo.25811860'
            '- This DOI covers all versions. For version 6.6.0 exactly, use https://doi.org/10.5281/zenodo.25811861'
            '- Source code: https://github.com/rodfernandez-uchile/LAMP_M3E'
            '- Cite also the scientific sources of the values you use (Help > References).'
            ''
            'License'
            '- MIT License, copyright (c) 2026 Rodrigo A. Fernández. The software is provided without warranty.'
            ''
            'Laboratory and logo'
            '- LAMP, Laboratory for Applied Magnetism and Paleomagnetism, Departamento de Geología, Universidad de Chile.'
            '- The LAMP logo was designed by Rodrigo A. Fernández. The logo image also shows the emblem of the FCFM, which belongs'
            '  to the Universidad de Chile and is not covered by the MIT License.'
            ''
            'Report a problem'
            '- https://github.com/rodfernandez-uchile/LAMP_M3E/issues'
            };
    otherwise
        txt = {'No help topic available.'};
end
end

