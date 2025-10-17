#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import math
import numpy as np

class ACSRCalculator:
    def __init__(self):
        # Display signature
        self.display_signature()
        
        # ACSR cable database from the table
        self.cables = {
            'Waxwing': {'diameter_in': 0.609, 'r_20c_mi': 0.3488, 'r_50c_mi': 0.3831, 'gmr_ft': 0.0198},
            'Partridge': {'diameter_in': 0.642, 'r_20c_mi': 0.3452, 'r_50c_mi': 0.3792, 'gmr_ft': 0.0217},
            'Ostrich': {'diameter_in': 0.68, 'r_20c_mi': 0.307, 'r_50c_mi': 0.3372, 'gmr_ft': 0.0229},
            'Merlin': {'diameter_in': 0.684, 'r_20c_mi': 0.2767, 'r_50c_mi': 0.3037, 'gmr_ft': 0.0222},
            'Linnet': {'diameter_in': 0.721, 'r_20c_mi': 0.2737, 'r_50c_mi': 0.3006, 'gmr_ft': 0.0243},
            'Oriole': {'diameter_in': 0.741, 'r_20c_mi': 0.2719, 'r_50c_mi': 0.2987, 'gmr_ft': 0.0255},
            'Chickadee': {'diameter_in': 0.743, 'r_20c_mi': 0.2342, 'r_50c_mi': 0.2572, 'gmr_ft': 0.0241},
            'Ibis': {'diameter_in': 0.783, 'r_20c_mi': 0.2323, 'r_50c_mi': 0.2551, 'gmr_ft': 0.0264},
            'Pelican': {'diameter_in': 0.814, 'r_20c_mi': 0.1957, 'r_50c_mi': 0.2148, 'gmr_ft': 0.0264},
            'Flicker': {'diameter_in': 0.846, 'r_20c_mi': 0.1943, 'r_50c_mi': 0.2134, 'gmr_ft': 0.0284},
            'Hawk': {'diameter_in': 0.858, 'r_20c_mi': 0.1931, 'r_50c_mi': 0.212, 'gmr_ft': 0.0289},
            'Hen': {'diameter_in': 0.883, 'r_20c_mi': 0.1919, 'r_50c_mi': 0.2107, 'gmr_ft': 0.0304},
            'Osprey': {'diameter_in': 0.879, 'r_20c_mi': 0.1679, 'r_50c_mi': 0.1843, 'gmr_ft': 0.0284},
            'Parakeet': {'diameter_in': 0.914, 'r_20c_mi': 0.1669, 'r_50c_mi': 0.1832, 'gmr_ft': 0.0306},
            'Dove': {'diameter_in': 0.927, 'r_20c_mi': 0.1663, 'r_50c_mi': 0.1826, 'gmr_ft': 0.0314},
            'Rook': {'diameter_in': 0.977, 'r_20c_mi': 0.1461, 'r_50c_mi': 0.1603, 'gmr_ft': 0.0327},
            'Grosbeak': {'diameter_in': 0.99, 'r_20c_mi': 0.1454, 'r_50c_mi': 0.1596, 'gmr_ft': 0.0335},
            'Drake': {'diameter_in': 1.108, 'r_20c_mi': 0.1172, 'r_50c_mi': 0.1284, 'gmr_ft': 0.0373},
            'Tern': {'diameter_in': 1.063, 'r_20c_mi': 0.1188, 'r_50c_mi': 0.1302, 'gmr_ft': 0.0352},
            'Rail': {'diameter_in': 1.165, 'r_20c_mi': 0.0997, 'r_50c_mi': 0.1092, 'gmr_ft': 0.0386},
            'Cardinal': {'diameter_in': 1.196, 'r_20c_mi': 0.0988, 'r_50c_mi': 0.1082, 'gmr_ft': 0.0402},
            'Ortolan': {'diameter_in': 1.213, 'r_20c_mi': 0.0924, 'r_50c_mi': 0.1011, 'gmr_ft': 0.0402},
            'Bluejay': {'diameter_in': 1.259, 'r_20c_mi': 0.0861, 'r_50c_mi': 0.0941, 'gmr_ft': 0.0415},
            'Finch': {'diameter_in': 1.293, 'r_20c_mi': 0.0856, 'r_50c_mi': 0.0937, 'gmr_ft': 0.0436},
            'Bittem': {'diameter_in': 1.345, 'r_20c_mi': 0.0762, 'r_50c_mi': 0.0832, 'gmr_ft': 0.0444},
            'Pheasant': {'diameter_in': 1.382, 'r_20c_mi': 0.0751, 'r_50c_mi': 0.0821, 'gmr_ft': 0.0466},
            'Bobolink': {'diameter_in': 1.427, 'r_20c_mi': 0.0684, 'r_50c_mi': 0.0746, 'gmr_ft': 0.047},
            'Plover': {'diameter_in': 1.465, 'r_20c_mi': 0.0673, 'r_50c_mi': 0.0735, 'gmr_ft': 0.0494},
            'Lapwing': {'diameter_in': 1.502, 'r_20c_mi': 0.0623, 'r_50c_mi': 0.0678, 'gmr_ft': 0.0498},
            'Falcon': {'diameter_in': 1.545, 'r_20c_mi': 0.0612, 'r_50c_mi': 0.0667, 'gmr_ft': 0.0523},
            'Bluebird': {'diameter_in': 1.762, 'r_20c_mi': 0.0476, 'r_50c_mi': 0.0515, 'gmr_ft': 0.0586}
        }
        
        # Unit conversions
        self.FT_TO_M = 0.3048
        self.MI_TO_KM = 1.60934
        self.IN_TO_M = 0.0254
        self.KM_TO_MI = 0.621371
        self.CM_TO_M = 0.01

    def display_signature(self):
        """Display program signature"""
        print("\n" + "★" * 70)
        print("★" + " " * 68 + "★")
        print("★              ACSR TRANSMISSION LINE CALCULATOR                 ★")
        print("★" + " " * 68 + "★")
        print("★           Written by: Dr. Babak Nia                            ★")
        print("★           Power System Analysis Course Training                ★")
        print("★" + " " * 68 + "★")
        print("★" * 70)
        print()

    def calculate_gmrl_bundle(self, cable_name, bundle_config, distance_between_conductors_cm):
        """
        Calculate GMRL for bundle configuration
        GMRL = (GMR * d12 * d13 * ... * d1n)^(1/n)
        """
        cable_data = self.cables[cable_name]
        gmr_m = cable_data['gmr_ft'] * self.FT_TO_M  # Convert GMR to meters
        
        n = bundle_config['number_of_conductors']
        configuration = bundle_config['type']
        
        # Convert distance from cm to meters
        distance_between_conductors = distance_between_conductors_cm * self.CM_TO_M
        
        distances = []
        
        if n == 1:
            # Single conductor
            return gmr_m
            
        elif n == 2:
            # Two conductors - linear
            d12 = distance_between_conductors
            distances = [gmr_m, d12]
            
        elif n == 3:
            if configuration == 'triangle':
                # Equilateral triangle
                d12 = distance_between_conductors
                d13 = distance_between_conductors  # All sides equal
                distances = [gmr_m, d12, d13]
            else:
                # Linear arrangement
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                distances = [gmr_m, d12, d13]
                
        elif n == 4:
            if configuration == 'square':
                # Square configuration
                d12 = distance_between_conductors
                d13 = math.sqrt(2) * distance_between_conductors  # Diagonal
                d14 = distance_between_conductors
                distances = [gmr_m, d12, d13, d14]
            else:
                # Linear arrangement
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                d14 = 3 * distance_between_conductors
                distances = [gmr_m, d12, d13, d14]
                
        elif n == 5:
            if configuration == 'pentagon':
                # Regular pentagon
                d12 = distance_between_conductors
                # For pentagon, distances to other conductors
                angle = 2 * math.pi / 5
                d13 = 2 * distance_between_conductors * math.sin(angle)
                d14 = 2 * distance_between_conductors * math.sin(2 * angle)
                d15 = 2 * distance_between_conductors * math.sin(3 * angle)
                distances = [gmr_m, d12, d13, d14, d15]
            else:
                # Linear arrangement
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                d14 = 3 * distance_between_conductors
                d15 = 4 * distance_between_conductors
                distances = [gmr_m, d12, d13, d14, d15]
                
        elif n == 6:
            if configuration == 'hexagon':
                # Regular hexagon
                d12 = distance_between_conductors
                d13 = math.sqrt(3) * distance_between_conductors
                d14 = 2 * distance_between_conductors
                d15 = math.sqrt(3) * distance_between_conductors
                d16 = distance_between_conductors
                distances = [gmr_m, d12, d13, d14, d15, d16]
            else:
                # Linear arrangement
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                d14 = 3 * distance_between_conductors
                d15 = 4 * distance_between_conductors
                d16 = 5 * distance_between_conductors
                distances = [gmr_m, d12, d13, d14, d15, d16]
        
        # Calculate GMRL = (product of distances)^(1/n)
        product = 1.0
        for dist in distances:
            product *= dist
            
        gmrl = product ** (1.0 / n)
        return gmrl

    def calculate_gmrc_bundle(self, cable_name, bundle_config, distance_between_conductors_cm):
        """
        Calculate GMRC for bundle configuration
        GMRC = (r * d12 * d13 * ... * d1n)^(1/n)
        where r is the conductor radius
        """
        cable_data = self.cables[cable_name]
        radius_m = (cable_data['diameter_in'] / 2) * self.IN_TO_M  # Convert radius to meters
        
        n = bundle_config['number_of_conductors']
        configuration = bundle_config['type']
        
        # Convert distance from cm to meters
        distance_between_conductors = distance_between_conductors_cm * self.CM_TO_M
        
        distances = []
        
        # Same distance logic as GMRL but starting with radius instead of GMR
        if n == 1:
            return radius_m
            
        elif n == 2:
            d12 = distance_between_conductors
            distances = [radius_m, d12]
            
        elif n == 3:
            if configuration == 'triangle':
                d12 = distance_between_conductors
                d13 = distance_between_conductors
                distances = [radius_m, d12, d13]
            else:
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                distances = [radius_m, d12, d13]
                
        elif n == 4:
            if configuration == 'square':
                d12 = distance_between_conductors
                d13 = math.sqrt(2) * distance_between_conductors
                d14 = distance_between_conductors
                distances = [radius_m, d12, d13, d14]
            else:
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                d14 = 3 * distance_between_conductors
                distances = [radius_m, d12, d13, d14]
                
        elif n == 5:
            if configuration == 'pentagon':
                d12 = distance_between_conductors
                angle = 2 * math.pi / 5
                d13 = 2 * distance_between_conductors * math.sin(angle)
                d14 = 2 * distance_between_conductors * math.sin(2 * angle)
                d15 = 2 * distance_between_conductors * math.sin(3 * angle)
                distances = [radius_m, d12, d13, d14, d15]
            else:
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                d14 = 3 * distance_between_conductors
                d15 = 4 * distance_between_conductors
                distances = [radius_m, d12, d13, d14, d15]
                
        elif n == 6:
            if configuration == 'hexagon':
                d12 = distance_between_conductors
                d13 = math.sqrt(3) * distance_between_conductors
                d14 = 2 * distance_between_conductors
                d15 = math.sqrt(3) * distance_between_conductors
                d16 = distance_between_conductors
                distances = [radius_m, d12, d13, d14, d15, d16]
            else:
                d12 = distance_between_conductors
                d13 = 2 * distance_between_conductors
                d14 = 3 * distance_between_conductors
                d15 = 4 * distance_between_conductors
                d16 = 5 * distance_between_conductors
                distances = [radius_m, d12, d13, d14, d15, d16]
        
        product = 1.0
        for dist in distances:
            product *= dist
            
        gmrc = product ** (1.0 / n)
        return gmrc

    def calculate_gmd_triangle_from_sides(self, d_ab, d_bc, d_ca):
        """
        Calculate GMD for triangle configuration from side lengths
        GMD = (d_ab * d_bc * d_ca)^(1/3)
        """
        return (d_ab * d_bc * d_ca) ** (1.0/3.0)

    def calculate_gmd_triangle_from_height(self, height, d_b, d_c):
        """
        Calculate GMD for triangle configuration from height and base distances
        A is the tip, BC is the base
        height = orthogonal distance from A to BC
        d_b = distance from B to foot of orthogonal
        d_c = distance from C to foot of orthogonal
        """
        # Calculate side lengths using Pythagorean theorem
        d_ab = math.sqrt(height**2 + d_b**2)  # A to B
        d_ac = math.sqrt(height**2 + d_c**2)  # A to C
        d_bc = d_b + d_c  # B to C
        
        return self.calculate_gmd_triangle_from_sides(d_ab, d_bc, d_ac)

    def calculate_gmd_linear(self, d_ab, d_bc):
        """
        Calculate GMD for linear tower configuration
        GMD = (d_ab * d_bc * d_ca)^(1/3)
        Where d_ca = d_ab + d_bc (distance from C to A)
        """
        d_ca = d_ab + d_bc
        return (d_ab * d_bc * d_ca) ** (1.0/3.0)

    def calculate_gmd_tower(self, tower_config, option, param1, param2, param3=None):
        """
        Calculate GMD for tower configuration
        """
        if tower_config == 'triangle':
            if option == 1:
                # Option 1: Direct side lengths
                d_ab = param1
                d_bc = param2
                d_ca = param3
                gmd = self.calculate_gmd_triangle_from_sides(d_ab, d_bc, d_ca)
            else:
                # Option 2: Height and base distances
                height = param1
                d_b = param2
                d_c = param3
                gmd = self.calculate_gmd_triangle_from_height(height, d_b, d_c)
                
        elif tower_config == 'linear':
            # For linear configuration: distance A-B and B-C
            d_ab = param1
            d_bc = param2
            gmd = self.calculate_gmd_linear(d_ab, d_bc)
        else:
            raise ValueError("Unsupported tower configuration")
            
        return gmd

    def calculate_resistance_at_temperature(self, cable_name, temperature_c):
        """
        Calculate resistance at given temperature
        RT = R50 + (T-50) * (R50 - R20) / 30
        """
        cable_data = self.cables[cable_name]
        r20 = cable_data['r_20c_mi']
        r50 = cable_data['r_50c_mi']
        
        rt = r50 + (temperature_c - 50) * (r50 - r20) / 30.0
        return rt  # ohms/mile

    def calculate_resistance_per_km(self, resistance_per_mile):
        """
        Convert resistance from ohms/mile to ohms/km
        """
        return resistance_per_mile / self.MI_TO_KM

    def calculate_line_parameters(self, cable_name, bundle_config, distance_between_conductors_cm,
                                tower_config, tower_option, tower_param1, tower_param2, tower_param3, 
                                temperature_c, line_length_km):
        """
        Calculate all line parameters
        """
        # Convert length to meters and miles
        line_length_m = line_length_km * 1000
        line_length_mi = line_length_km * self.KM_TO_MI
        
        # Calculate geometric parameters
        gmrl = self.calculate_gmrl_bundle(cable_name, bundle_config, distance_between_conductors_cm)
        gmrc = self.calculate_gmrc_bundle(cable_name, bundle_config, distance_between_conductors_cm)
        gmd = self.calculate_gmd_tower(tower_config, tower_option, tower_param1, tower_param2, tower_param3)
        
        # Calculate inductance (H/m)
        inductance = (2e-7) * math.log(gmd / gmrl)
        
        # Calculate inductive reactance
        xl_ohm_km = 75.4 * math.log(gmd / gmrl)  # mili-ohms/km
        xl_ohm_mi = 121.319 * math.log(gmd / gmrl)  # mili-ohms/mile
        
        # Calculate capacitance (F/m)
        capacitance = (55.56e-12) / math.log(gmd / gmrc)  # pF/m
        
        # Calculate capacitive reactance
        xc_mohm_km = 47.68 * math.log(gmd / gmrc)  # Mega-ohms·km
        xc_mohm_mi = 29.63 * math.log(gmd / gmrc)  # Mega-ohms·mile
        
        # Calculate resistance
        resistance_per_conductor_mi = self.calculate_resistance_at_temperature(cable_name, temperature_c)
        n = bundle_config['number_of_conductors']
        bundle_resistance_mi = resistance_per_conductor_mi / n
        
        # Convert to ohms per km
        resistance_per_conductor_km = self.calculate_resistance_per_km(resistance_per_conductor_mi)
        bundle_resistance_km = self.calculate_resistance_per_km(bundle_resistance_mi)
        
        # Convert to total line resistance
        total_resistance_ohm = bundle_resistance_km * line_length_km
        
        # Convert reactances for total line length
        total_xl_ohm = (xl_ohm_km / 1000) * line_length_km  # Convert to ohms
        total_xc_ohm = (xc_mohm_km * 1e6) / line_length_km  # Convert to ohms
        
        results = {
            'gmrl': gmrl,
            'gmrc': gmrc,
            'gmd': gmd,
            'inductance_h_per_m': inductance,
            'capacitance_f_per_m': capacitance,
            'inductive_reactance': {
                'per_km_mohm': xl_ohm_km,
                'per_mile_mohm': xl_ohm_mi,
                'total_ohm': total_xl_ohm
            },
            'capacitive_reactance': {
                'per_km_mohm': xc_mohm_km,
                'per_mile_mohm': xc_mohm_mi,
                'total_ohm': total_xc_ohm
            },
            'resistance': {
                'per_conductor_mi': resistance_per_conductor_mi,
                'per_conductor_km': resistance_per_conductor_km,
                'bundle_mi': bundle_resistance_mi,
                'bundle_km': bundle_resistance_km,
                'total_ohm': total_resistance_ohm
            }
        }
        
        return results

def main():
    calculator = ACSRCalculator()
    
    print("🔌 ACSR Transmission Line Parameter Calculator")
    print("=" * 60)
    
    # Display available cables
    print("\nAvailable ACSR Cables:")
    cables = list(calculator.cables.keys())
    for i, cable in enumerate(cables, 1):
        print(f"{i:2d}. {cable}")
    
    while True:
        try:
            # Get user inputs
            print("\n" + "=" * 60)
            cable_choice = int(input("\nSelect cable (1-31): ")) - 1
            cable_name = cables[cable_choice]
            
            print(f"\nSelected: {cable_name}")
            
            # Bundle configuration
            print("\nBundle Configuration:")
            print("1. Single conductor")
            print("2. Two conductors (linear)")
            print("3. Three conductors (triangle)")
            print("4. Three conductors (linear)")
            print("5. Four conductors (square)")
            print("6. Four conductors (linear)")
            print("7. Five conductors (pentagon)")
            print("8. Five conductors (linear)")
            print("9. Six conductors (hexagon)")
            print("10. Six conductors (linear)")
            
            bundle_choice = int(input("Select bundle configuration (1-10): "))
            
            bundle_configs = {
                1: {'number_of_conductors': 1, 'type': 'single'},
                2: {'number_of_conductors': 2, 'type': 'linear'},
                3: {'number_of_conductors': 3, 'type': 'triangle'},
                4: {'number_of_conductors': 3, 'type': 'linear'},
                5: {'number_of_conductors': 4, 'type': 'square'},
                6: {'number_of_conductors': 4, 'type': 'linear'},
                7: {'number_of_conductors': 5, 'type': 'pentagon'},
                8: {'number_of_conductors': 5, 'type': 'linear'},
                9: {'number_of_conductors': 6, 'type': 'hexagon'},
                10: {'number_of_conductors': 6, 'type': 'linear'}
            }
            
            bundle_config = bundle_configs[bundle_choice]
            distance_between_cm = float(input("Distance between conductors in bundle (cm): "))
            
            # Tower configuration
            print("\nTower Configuration:")
            print("1. Triangular")
            print("2. Linear")
            tower_choice = int(input("Select tower configuration (1-2): "))
            
            tower_config = 'triangle' if tower_choice == 1 else 'linear'
            
            if tower_config == 'triangle':
                print("\nTriangle Configuration Options:")
                print("1. Enter side lengths (A-B, B-C, C-A)")
                print("2. Enter height and base distances (A to BC, B to foot, C to foot)")
                triangle_option = int(input("Select option (1-2): "))
                
                if triangle_option == 1:
                    d_ab = float(input("Distance between phase A and B (meters): "))
                    d_bc = float(input("Distance between phase B and C (meters): "))
                    d_ca = float(input("Distance between phase C and A (meters): "))
                    tower_option = 1
                    param1, param2, param3 = d_ab, d_bc, d_ca
                else:
                    height = float(input("Height from A to line BC (meters): "))
                    d_b = float(input("Distance from B to foot of orthogonal (meters): "))
                    d_c = float(input("Distance from C to foot of orthogonal (meters): "))
                    tower_option = 2
                    param1, param2, param3 = height, d_b, d_c
            else:
                # Linear configuration - Preferred method: A-B and B-C distances
                d_ab = float(input("Distance between phase A and B (meters): "))
                d_bc = float(input("Distance between phase B and C (meters): "))
                tower_option = 1
                param1, param2, param3 = d_ab, d_bc, None
            
            temperature = float(input("Ambient temperature (°C): "))
            length = float(input("Transmission line length (km): "))
            
            # Calculate parameters
            results = calculator.calculate_line_parameters(
                cable_name, bundle_config, distance_between_cm,
                tower_config, tower_option, param1, param2, param3,
                temperature, length
            )
            
            # Display results
            print("\n" + "=" * 60)
            print("📊 CALCULATION RESULTS")
            print("=" * 60)
            print(f"Cable: {cable_name}")
            print(f"Bundle: {bundle_config['number_of_conductors']} conductors ({bundle_config['type']})")
            print(f"Bundle spacing: {distance_between_cm} cm")
            print(f"Tower: {tower_config} configuration")
            if tower_config == 'triangle':
                if tower_option == 1:
                    print(f"Side lengths: A-B={param1}m, B-C={param2}m, C-A={param3}m")
                else:
                    print(f"Height: {param1}m, Base distances: B={param2}m, C={param3}m")
            else:
                print(f"Phase distances: A-B={param1}m, B-C={param2}m")
            print(f"Temperature: {temperature}°C")
            print(f"Line Length: {length} km")
            
            print(f"\nGeometric Parameters:")
            print(f"GMRL = {results['gmrl']:.6f} m")
            print(f"GMRC = {results['gmrc']:.6f} m")
            print(f"GMD  = {results['gmd']:.6f} m")
            
            print(f"\nLine Parameters per meter:")
            print(f"Inductance  = {results['inductance_h_per_m']:.2e} H/m")
            print(f"Capacitance = {results['capacitance_f_per_m']:.2e} F/m")
            
            print(f"\nResistance:")
            print(f"Per conductor = {results['resistance']['per_conductor_mi']:.4f} Ω/mile")
            print(f"Per conductor = {results['resistance']['per_conductor_km']:.4f} Ω/km")
            print(f"Bundle resistance = {results['resistance']['bundle_mi']:.4f} Ω/mile")
            print(f"Bundle resistance = {results['resistance']['bundle_km']:.4f} Ω/km")
            print(f"Total line resistance = {results['resistance']['total_ohm']:.4f} Ω")
            
            print(f"\nInductive Reactance:")
            print(f"Per km  = {results['inductive_reactance']['per_km_mohm']:.2f} mΩ/km")
            print(f"Per mile = {results['inductive_reactance']['per_mile_mohm']:.2f} mΩ/mile")
            print(f"Total   = {results['inductive_reactance']['total_ohm']:.4f} Ω")
            
            print(f"\nCapacitive Reactance:")
            print(f"Per km  = {results['capacitive_reactance']['per_km_mohm']:.2f} MΩ·km")
            print(f"Per mile = {results['capacitive_reactance']['per_mile_mohm']:.2f} MΩ·mile")
            print(f"Total   = {results['capacitive_reactance']['total_ohm']:.4f} Ω")
            
            # Display signature at the end
            print("\n" + "=" * 60)
            print("Program written by: Dr. Babak Nia")
            print("Power System Analysis Course Training")
            print("=" * 60)
            
            # Ask if user wants another calculation
            another = input("\nPerform another calculation? (y/n): ").lower()
            if another != 'y':
                break
                
        except (ValueError, IndexError, KeyError) as e:
            print(f"Error: Invalid input. Please try again. ({e})")
        except Exception as e:
            print(f"Error: {e}")

if __name__ == "__main__":
    main()


# In[ ]:




