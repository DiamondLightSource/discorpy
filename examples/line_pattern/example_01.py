"""
Example showing how to process a line-pattern image.
Functions used available from Discorpy 1.4.

Author: Nghia Vo
"""

import timeit
import discorpy.losa.loadersaver as losa
import discorpy.prep.preprocessing as prep
import discorpy.prep.linepattern as lprep
import discorpy.proc.processing as proc
import discorpy.post.postprocessing as post

time_start = timeit.default_timer()
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# Initial parameters
file_path = "../../data/line_pattern_01.jpg"
output_base = "E:/correction/"
num_coef = 5  # Number of polynomial coefficients


# Load a line-pattern image.
print("1-> Load image: {}".format(file_path))
mat0 = losa.load_image(file_path)
(height, width) = mat0.shape

# Optional: Normalizing background
# mat0 = prep.normalization_fft(mat0)

print("2-> Calculate slope and distance between lines!!!")
slope_hor, dist_hor = lprep.calc_slope_distance_hor_lines(mat0)
slope_ver, dist_ver = lprep.calc_slope_distance_ver_lines(mat0)
print("   Horizontal slope: ", slope_hor, " Distance: ", dist_hor)
print("   Vertical slope: ", slope_ver, " Distance: ", dist_ver)

print("3-> Extract reference-points !!!!")
list_points_hor_lines = lprep.get_cross_points_hor_lines(mat0, slope_ver, dist_ver, ratio=1.0, sensitive=0.1)
list_points_ver_lines = lprep.get_cross_points_ver_lines(mat0, slope_hor, dist_hor, ratio=1.0, sensitive=0.1)
losa.save_plot_points(output_base + "/hor_points.png", list_points_hor_lines, height, width)
losa.save_plot_points(output_base + "/ver_points.png", list_points_ver_lines, height, width)


print("4-> Group points into lines !!!!")
list_hor_lines = prep.group_dots_hor_lines(list_points_hor_lines, slope_hor, dist_hor)
list_ver_lines = prep.group_dots_ver_lines(list_points_ver_lines, slope_ver, dist_ver)
# Optional: remove residual dots
list_hor_lines = prep.remove_residual_dots_hor(list_hor_lines, slope_hor, 2.0)
list_ver_lines = prep.remove_residual_dots_ver(list_ver_lines, slope_ver, 2.0)


print("5-> Correct perspective effect !!!!")
perspective = True

if perspective is True:
    try:
        # Find center of distortion
        xcenter, ycenter = proc.find_center_based_vanishing_points_iteration(
            list_hor_lines, list_ver_lines, iteration=2)
        print(f"Center of distortion: X-center {xcenter}. Y-center {ycenter}")
        # Correct perspective distortion
        list_hor_lines, list_ver_lines = proc.correct_perspective_effect(
            list_hor_lines, list_ver_lines, xcenter, ycenter)
    except AttributeError:
        raise ValueError(
            "Robust perspective correction only available from Discorpy 1.7!!!")
losa.save_plot_image(output_base + "/hor_lines.png", list_hor_lines, height, width)
losa.save_plot_image(output_base + "/ver_lines.png", list_ver_lines, height, width)

# Check if the distortion is significant.
list_hor_data = post.calc_residual_hor(list_hor_lines, 0.0, 0.0)
losa.save_residual_plot(output_base + "/residual_horizontal_points_before.png",
                      list_hor_data, height, width)
list_ver_data = post.calc_residual_ver(list_ver_lines, 0.0, 0.0)
losa.save_residual_plot(output_base + "/residual_vertical_points_before.png",
                      list_ver_data, height, width)

print("6-> Calculate the centre of distortion !!!!")
if not perspective:
    (xcenter, ycenter) = proc.find_cod_coarse(list_hor_lines, list_ver_lines)
    print("   X-center: {0}, Y-center: {1}".format(xcenter, ycenter))

print("7-> Calculate radial distortion coefficients !!!!")
list_fact = proc.calc_coef_backward(list_hor_lines, list_ver_lines, xcenter, ycenter, num_coef)

# Output
print("8-> Apply correction to image !!!!")
corrected_mat = post.unwarp_image_backward(mat0, xcenter, ycenter, list_fact)
losa.save_image(output_base + "/corrected_image.tif", corrected_mat)
losa.save_metadata_txt(output_base + "/coefficients.txt", xcenter, ycenter, list_fact)
losa.save_image(output_base + "/difference.tif", mat0 - corrected_mat)

# Check the correction results
list_uhor_lines = post.unwarp_line_backward(
    list_hor_lines, xcenter, ycenter, list_fact)
list_uver_lines = post.unwarp_line_backward(
    list_ver_lines, xcenter, ycenter, list_fact)
list_hor_data = post.calc_residual_hor(list_uhor_lines, xcenter, ycenter)
list_ver_data = post.calc_residual_ver(list_uver_lines, xcenter, ycenter)
losa.save_residual_plot(
    output_base + "/residual_horizontal_points_after.png",
    list_hor_data, height, width)
losa.save_residual_plot(
    output_base + "/residual_vertical_points_after.png",
    list_ver_data, height, width)
print("!!! Done !!!!")
