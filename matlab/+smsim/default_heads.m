function [char_head, int_head, real_head] = default_heads()
%DEFAULT_HEADS  Null SMC headers: char_head (11 lines of '*'), int_head (48 values of -32768), real_head (50 values of 1.7e38).
%   Ports smcio.default_heads. char_head is an 11 by 1 cellstr, int_head a 48 by 1 double, real_head a 50 by 1 single.
char_head = repmat({'*'}, 11, 1);
int_head = -32768 * ones(48, 1);
real_head = single(1.7e38) * ones(50, 1, 'single');
end
