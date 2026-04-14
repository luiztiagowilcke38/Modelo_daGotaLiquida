import numpy as np
import matplotlib.pyplot as plt

class LiquidDropModel:
    """
    Implementação completa do Modelo da Gota Líquida (LDM) 
    baseada na fórmula semi-empírica de massa de Bethe-Weizsäcker.
    """
    def __init__(self):
        # Coeficientes em MeV (Valores padrão de Wapstra)
        self.av = 15.8    # Volume
        self.as_ = 18.3   # Superfície
        self.ac = 0.714   # Coulomb
        self.aa = 23.2    # Assimetria
        self.ap = 12.0    # Emparelhamento (Pairing)

    def calculate_binding_energy(self, A, Z):
        """Calcula a energia de ligação total B(A, Z)."""
        # Termo de Volume
        ev = self.av * A
        # Termo de Superfície
        es = self.as_ * A**(2/3)
        # Termo de Coulomb
        ec = self.ac * Z * (Z - 1) / A**(1/3)
        # Termo de Assimetria
        ea = self.aa * (A - 2 * Z)**2 / A
        # Termo de Emparelhamento
        if A % 2 != 0:
            delta = 0
        elif Z % 2 == 0:
            delta = self.ap / np.sqrt(A)
        else:
            delta = -self.ap / np.sqrt(A)
        
        return ev - es - ec - ea + delta

    def analyze_isotopes(self, element_name, Z, mass_range):
        """Analisa uma série de isótopos para um dado Z."""
        results = []
        for A in mass_range:
            be = self.calculate_binding_energy(A, Z)
            results.append({
                'A': A,
                'BE_total': be,
                'BE_per_nucleon': be / A
            })
        return results

def run_nuclear_analysis():
    ldm = LiquidDropModel()
    
    # Isótopos de interesse: Urânio (Z=92) e Plutônio (Z=94)
    uranium_isotopes = [233, 234, 235, 236, 238]
    plutonium_isotopes = [238, 239, 240, 241, 242]
    
    u_data = ldm.analyze_isotopes("Urânio", 92, uranium_isotopes)
    pu_data = ldm.analyze_isotopes("Plutônio", 94, plutonium_isotopes)
    
    print("-" * 50)
    print(f"{'Isótopo':<10} | {'E. Ligação Total (MeV)':<22} | {'MeV/Nucleon':<12}")
    print("-" * 50)
    
    for d in u_data:
        print(f"U-{d['A']:<8} | {d['BE_total']:>22.2f} | {d['BE_per_nucleon']:>12.4f}")
    for d in pu_data:
        print(f"Pu-{d['A']:<7} | {d['BE_total']:>22.2f} | {d['BE_per_nucleon']:>12.4f}")
    print("-" * 50)

    # Visualização da Estabilidade
    plt.figure(figsize=(10, 6))
    
    u_as = [d['A'] for d in u_data]
    u_bes = [d['BE_per_nucleon'] for d in u_data]
    pu_as = [d['A'] for d in pu_data]
    pu_bes = [d['BE_per_nucleon'] for d in pu_data]
    
    plt.plot(u_as, u_bes, 'ro-', label='Urânio (Z=92)')
    plt.plot(pu_as, pu_bes, 'bs-', label='Plutônio (Z=94)')
    
    plt.title('Estabilidade Nuclear via Modelo da Gota Líquida')
    plt.xlabel('Número de Massa (A)')
    plt.ylabel('Energia de Ligação por Nucleon (MeV/A)')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig('Modelo da Gota-Liquida/estabilidade_comparativa.png')
    plt.show()

if __name__ == "__main__":
    run_nuclear_analysis()
