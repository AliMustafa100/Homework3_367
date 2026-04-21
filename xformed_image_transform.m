function [xformed_image, theta] = xformed_image_transform(fixed_pts, moving_pts, moving_image)
%XFORMED_IMAGE_TRANSFORM Assignment-required function signature.
%   Wrapper around the similarity least-squares implementation.
    [xformed_image, theta] = transform_image(fixed_pts, moving_pts, moving_image);
end
