import os
import glob
import pandas as pd
from cclib.io import ccread
from cclib.parser import ccopen
import numpy as np

def parse_gaussian_logs(log_dir="data/raw/gaussian_inputs", output_csv="data/processed/dataset.csv"):
    """
    cclib를 이용해 Gaussian .log 파일들을 파싱하고 ML을 위한 데이터프레임을 생성합니다.
    """
    os.makedirs(os.path.dirname(output_csv), exist_ok=True)
    
    log_files = glob.glob(os.path.join(log_dir, "*.log"))
    if not log_files:
        print(f"No .log files found in {log_dir}")
        return
        
    print(f"Parsing {len(log_files)} log files using cclib...")
    
    results = []
    
    for log_file in log_files:
        filename = os.path.basename(log_file)
        rxn_name = filename.replace("_ts_guess.log", "")
        
        try:
            # cclib로 파일 파싱
            data = ccread(log_file)
            
            if data is None:
                print(f"[Warning] cclib failed to parse {filename}")
                continue
                
            # --- 필수 추출 데이터 ---
            
            # 1. Energy (전자 에너지, B3LYP 결과값). cclib는 eV 단위로 저장함
            # SCF 에너지는 보통 data.scfenergies의 마지막 요소를 사용합니다.
            energy_ev = data.scfenergies[-1] if hasattr(data, 'scfenergies') else np.nan
            
            # 2. 진동수 (Frequencies). TS 검증을 위해 첫 번째 진동수를 확인
            freqs = data.vibfreqs if hasattr(data, 'vibfreqs') else []
            imag_freq = freqs[0] if len(freqs) > 0 and freqs[0] < 0 else None
            is_ts = (imag_freq is not None)
            
            # 3. 쌍극자 모멘트 (Dipole moment, Debye)
            dipole = data.moments[1] if hasattr(data, 'moments') and len(data.moments) > 1 else [np.nan, np.nan, np.nan]
            dipole_norm = np.linalg.norm(dipole) if not np.isnan(dipole[0]) else np.nan
            
            # 4. 부분 전하 (Mulliken 또는 APT)
            # data.atomcharges 딕셔너리에 저장됨. (예: {'mulliken': array(...), 'apt': array(...)})
            charges = getattr(data, 'atomcharges', {})
            # ML 피처링을 고려해 첫 번째 원자(주로 친핵체 또는 탄소)의 전하만 임시 기록하거나 배열 전체를 저장
            mulliken_charges = charges.get('mulliken', [])
            
            # 5. HOMO / LUMO 에너지 (eV)
            # data.moenergies[0] 에 알파 스핀 오비탈 존재. data.homos[0] 가 HOMO의 인덱스
            homo_idx = data.homos[0] if hasattr(data, 'homos') else -1
            if hasattr(data, 'moenergies') and homo_idx != -1:
                homo_energy = data.moenergies[0][homo_idx]
                lumo_energy = data.moenergies[0][homo_idx + 1] if len(data.moenergies[0]) > homo_idx + 1 else np.nan
            else:
                homo_energy, lumo_energy = np.nan, np.nan
            
            # 6. 최적화된 기하구조 좌표 (atomcoords의 마지막 스텝)
            coords = data.atomcoords[-1] if hasattr(data, 'atomcoords') else []
            num_atoms = len(coords)
            
            # 데이터 수합
            row = {
                'reaction_name': rxn_name,
                'scf_energy_ev': energy_ev,
                'is_valid_ts': is_ts,
                'imaginary_freq': imag_freq,
                'homo_ev': homo_energy,
                'lumo_ev': lumo_energy,
                'dipole_debye': dipole_norm,
                'num_atoms': num_atoms,
                # 리스트 데이터들은 문자열(JSON 형식)로 치환해 CSV에 저장하거나, 별도 NPY로 저장하는 것이 좋습니다.
                'atomic_numbers': str(data.atomnos.tolist()) if hasattr(data, 'atomnos') else "",
                'mulliken_charges': str(mulliken_charges.tolist()) if len(mulliken_charges) > 0 else ""
            }
            results.append(row)
            print(f"[Success] Parsed {filename} - Energy: {energy_ev:.2f} eV, TS: {is_ts}")
            
        except Exception as e:
            print(f"[Error] Failed on {filename}: {e}")

    # DataFrame 생성 및 CSV 저장
    if results:
        df = pd.DataFrame(results)
        df.to_csv(output_csv, index=False)
        print(f"\nSaved {len(results)} parsed records to {output_csv}")
        
        # 간단한 리포트 출력
        print("\n--- Parsed Dataset Summary ---")
        print(df[['reaction_name', 'scf_energy_ev', 'is_valid_ts', 'imaginary_freq']].head())
    else:
        print("No valid data parsed.")

if __name__ == "__main__":
    parse_gaussian_logs()
