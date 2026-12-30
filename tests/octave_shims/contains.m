function r=contains(s,p,varargin)
if iscell(s), r=cellfun(@(q)~isempty(strfind(q,p)),s); else r=~isempty(strfind(s,p)); end
end
