import numpy as np
import csv

def main():
    print("Loading data...")
    data = np.load('sn2_reactions.npz')
    
    # SN2 반응에 해당하는 N=6 분자들의 인덱스 찾기
    idx_6 = np.where(data['N'] == 6)[0]
    
    # 재현성을 위한 시드 설정 및 100개 무작위 샘플링
    np.random.seed(42)
    sampled_idx = np.random.choice(idx_6, 100, replace=False)
    
    # 원자 번호를 원소 기호로 변환 (결과 탐색에서 확인된 원소들 기준)
    atomic_symbols = {1: 'H', 6: 'C', 9: 'F', 17: 'Cl', 35: 'Br', 53: 'I'}
    
    output_filename = 'open_data_100_rxn.csv'
    
    print(f"Extracting 100 records and saving to {output_filename}...")
    with open(output_filename, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        # Gaussian 입력에 필요한 핵심 요소들을 저장할 컬럼명 지정
        writer.writerow(['original_idx', 'charge', 'multiplicity', 'energy_eV', 'geometry'])
        
        for idx in sampled_idx:
            z = data['Z'][idx]
            r = data['R'][idx]
            e = data['E'][idx]
            q = int(data['Q'][idx]) # 전하 (대부분 -1)
            
            # SN2 분자들은 대부분 singlet 상태 (다중도=1)
            multiplicity = 1 
            
            geom_lines = []
            for j in range(6):
                symbol = atomic_symbols.get(z[j], 'X')
                x, y, z_coord = r[j]
                geom_lines.append(f"{symbol:<2} {x:12.6f} {y:12.6f} {z_coord:12.6f}")
            
            geom_str = "\n".join(geom_lines)
            writer.writerow([idx, q, multiplicity, e, geom_str])
            
    print("Data extraction complete!")

if __name__ == "__main__":
    main()
