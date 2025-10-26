import os
from PIL import Image

# Define the base directory for the Geometries folder relative to this script
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
GEOMETRIES_FOLDER = os.path.join(BASE_DIR, "Geometries")

# Ensure the Geometries folder exists; create it if it doesn't
if not os.path.exists(GEOMETRIES_FOLDER):
    os.makedirs(GEOMETRIES_FOLDER)
    print(f"Created Geometries folder at: {GEOMETRIES_FOLDER}")

# Default image path (create a default image if it doesn't exist)
DEFAULT_IMAGE_PATH = os.path.join(GEOMETRIES_FOLDER, "default.png")
if not os.path.exists(DEFAULT_IMAGE_PATH):
    default_img = Image.new('RGBA', (200, 150), (100, 100, 100, 255))  # Grey default
    default_img.save(DEFAULT_IMAGE_PATH)
    print(f"Created default image at: {DEFAULT_IMAGE_PATH}")

# Dictionary mapping geometry names to image filenames
GEOMETRY_IMAGES = {
    "Through Crack in Infinite Plate": "Crack_in_Infinite_Plate.png",
    "Center Crack in Finite Plate": "Crack_in_Finite_Plate.png",
    "Edge Crack in Semi-Infinite Plate": "Edge_Crack_in_Semi_Infinite_Plate.png",
    "Edge Crack in Finite Plate": "Edge_Crack_in_Finite_Plate.png",
    "Symmetrical Double Edge Cracks": "Symmetrical_Double_Edge_Cracks.png",
    "Embedded Penny-Shaped Crack": "Embedded_Penny_Shaped_Crack.png",
    "Shallow Semi-Elliptical Crack (a/c<=1)": "Shallow_Semi_Elliptical_Crack.png",
    "Deep Semi-Elliptical Crack (a/c>1)": "Deep_Semi_Elliptical_Crack.png",
    "Quarter-Elliptical Corner Crack": "Quarter_Elliptical_Corner_Crack.png",
    "Radial Edge Crack in Circular Disk": "Radial_Edge_Crack_in_Circular_Disk.png",
    "Edge Crack with Right-Angle Corner": "Edge_Crack_with_Right_Angle_Corner.png",
    "Edge Crack with Angular Corner": "Edge_Crack_with_Angular_Corner.png",
    "Internal circumferential edge crack in thick Cylinder subjected to axisymmetric loading": "Internal_circumferential_edge_crack_in_thick_Cylinder_subjected_to_axisymmetric_loading.png",
    "Two internal symmetrical axial edge cracks in a thick cylinder subjected to symmetrical loading": "Two_internal_symmetrical_axial_edge_cracks_in_a_thick_cylinder_subjected_to_symmetrical_loading.png",
    "External axial edge crack in a thick cylinder": "External_axial_edge_crack_in_a_thick_cylinder.png",
    "Internal circumferential semi-elliptical surface crack in a thick cylinder": "Internal_circumferential_semi-elliptical_surface_crack_in_a_thick_cylinder.png",
    "Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0)": "Internal_axial_semi_elliptical_surface_crack_in_a_thick_cylinder_Ro_Ri_2.0.png",
    "Internal axial semi-elliptical surface crack in a thick cylinder(Ro/Ri=1.5)": "Internal_axial_semi_elliptical_surface_crack_in_a_thick_cylinder_Ro_Ri_1.5.png",
    "Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.25)": "Internal_axial_semi_elliptical_surface_crack_in_a_thick_cylinder_Ro_Ri_1.25.png",
    "Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.1)": "Internal_axial_semi_elliptical_surface_crack_in_a_thick_cylinder_Ro_Ri_1.1.png",
    "External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0)": "External_axial_semi_elliptical_surface_crack_in_a_thick_cylinder_Ro_Ri_2.0.png",
    "External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.5)": "External_axial_semi_elliptical_surface_crack_in_a_thick_cylinder_Ro_Ri_1.5.png",
    # Add more geometries as needed
}


# Function to get the image path for a specific geometry
def get_geometry_image(geom_name):
    """
    Returns the absolute path to the image for the given geometry name.
    Falls back to default.png if the specific image is missing.
    """
    if geom_name not in GEOMETRY_IMAGES:
        print(f"Warning: Geometry '{geom_name}' not found in image dictionary. Using default image.")
        return DEFAULT_IMAGE_PATH

    image_filename = GEOMETRY_IMAGES[geom_name]
    image_path = os.path.join(GEOMETRIES_FOLDER, image_filename)

    if not os.path.exists(image_path):
        print(f"Warning: Image for '{geom_name}' not found at {image_path}. Using default image.")
        return DEFAULT_IMAGE_PATH

    return image_path


# Optional: Pre-check all images and create dummies if missing
for geom_name, filename in GEOMETRY_IMAGES.items():
    image_path = os.path.join(GEOMETRIES_FOLDER, filename)
    if not os.path.exists(image_path):
        print(f"Image missing for '{geom_name}' at {image_path}. Creating dummy.")
        dummy_img = Image.new('RGBA', (200, 150), (100, 100, 100, 255))  # Grey dummy
        dummy_img.save(image_path)

if __name__ == "__main__":
    # Example usage
    for geom_name in GEOMETRY_IMAGES:
        print(f"{geom_name}: {get_geometry_image(geom_name)}")