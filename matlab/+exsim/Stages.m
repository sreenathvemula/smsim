classdef Stages < handle
    %STAGES  Collector of intermediate values for the stage tests. s = exsim.Stages(only) with only a cellstr of the
    %   tags to keep (empty: all). add(tag, v1, v2, ...) appends a row {tag, v1, v2, ...}. Python equivalent: the
    %   stages list or dict that run_exsim and computestochasticwave fill.
    properties
        rows = {}
        only = {}
    end
    methods
        function obj = Stages(only)
            if nargin > 0, obj.only = only; end
        end
        function add(obj, tag, varargin)
            if ~isempty(obj.only) && ~any(strcmp(obj.only, tag)), return, end
            obj.rows{end+1} = [{tag}, varargin];
        end
        function v = get(obj, tag)
            %GET  The row (cell) of the last entry with this tag, without the tag.
            k = find(strcmp(cellfun(@(r) r{1}, obj.rows, 'UniformOutput', false), tag), 1, 'last');
            v = obj.rows{k}(2:end);
        end
    end
end
