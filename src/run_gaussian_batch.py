import os
import subprocess
import time
import glob
from pathlib import Path
from tqdm import tqdm

def run_gaussian_batch(input_dir, g09_exe=r"C:\G09W\g09.exe"):
    """
    지정된 디렉토리 내의 모든 .gjf 파일을 Gaussian 09로 순차 계산합니다.
    """
    if not os.path.exists(g09_exe):
        print(f"[Error] Gaussian executable not found at: {g09_exe}")
        default_dir = os.path.dirname(g09_exe)
        print(f"Please check if {default_dir} exists and contains Gaussian.")
        return False
        
    g09_dir = os.path.dirname(g09_exe)
        
    # 환경 변수 설정 (Gaussian 실행에 필수적)
    # GAUSS_EXEDIR 이 설정되지 않으면 l1.exe 등을 찾지 못해 즉시 종료됨
    env = os.environ.copy()
    env["GAUSS_EXEDIR"] = g09_dir
    # 임시 계산 파일(RWFs, CHK 등)이 저장될 위치
    env["GAUSS_SCRDIR"] = os.path.join(g09_dir, 'Scratch') 
    
    os.makedirs(env["GAUSS_SCRDIR"], exist_ok=True)
    
    gjf_files = glob.glob(os.path.join(input_dir, "*.gjf"))
    if not gjf_files:
        print(f"No .gjf files found in {input_dir}")
        return False
        
    print(f"Found {len(gjf_files)} Gaussian input files.")
    
    success_cnt = 0
    fail_cnt = 0
    
    # tqdm을 이용한 진행률 표시
    for gjf_path in tqdm(gjf_files, desc="Running Gaussian Calculations"):
        gjf_file = Path(gjf_path)
        log_file = gjf_file.with_suffix('.log')
        chk_file = gjf_file.with_suffix('.chk')
        
        # 이전 실행에서 생성된 성공적인 log 파일이 있다면 스킵 (이어하기 기능)
        if log_file.exists():
            try:
                with open(log_file, 'r', encoding='utf-8', errors='ignore') as f:
                    if "Normal termination" in "".join(f.readlines()[-10:]):
                        success_cnt += 1
                        continue # 이미 완료된 계산은 건너뜀
            except:
                pass

        # Windows G09W command
        cmd = [g09_exe, str(gjf_file), str(log_file)]
        
        # G09W는 현재 디렉토리에 .chk 파일을 생성하는 경향이 있으므로
        # 워킹 디렉토리 자체를 입력 파일이 있는 곳으로 변경하여 실행
        working_dir = str(gjf_file.parent)
        
        try:
            # check=False 니까 에러가 나도 파이썬이 멈추지 않음
            process = subprocess.run(
                cmd, 
                env=env, 
                cwd=working_dir,
                capture_output=True, # G09W.exe 자체 콘솔 출력을 억제
                text=True
            )
            
            # 종료 후 성공 여부 판별
            if log_file.exists():
                with open(log_file, 'r', encoding='utf-8', errors='ignore') as f:
                    if "Normal termination" in "".join(f.readlines()[-10:]):
                        success_cnt += 1
                    else:
                        fail_cnt += 1
                        tqdm.write(f"[Warning] {gjf_file.name} failed. Check log.")
            else:
                fail_cnt += 1
                tqdm.write(f"[Error] {gjf_file.name} failed to generate log.")
                
            # (선택) 하드디스크 용량 절약을 위해 불필요한 .chk 파일 삭제
            if chk_file.exists() and False: # 현재는 False 로 설정해 CHK 보존 (필요시 True)
                os.remove(chk_file)
                
        except Exception as e:
            tqdm.write(f"[Exception] Error running {gjf_file.name}: {e}")
            fail_cnt += 1

    print("-" * 50)
    print(f"Batch calculation complete!")
    print(f"Total: {len(gjf_files)} | Success: {success_cnt} | Failed: {fail_cnt}")
    
    return True

if __name__ == "__main__":
    input_directory = os.path.abspath("data/raw/gaussian_inputs")
    run_gaussian_batch(input_directory)
