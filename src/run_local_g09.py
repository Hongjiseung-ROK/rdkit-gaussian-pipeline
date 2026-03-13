import os
import subprocess
import time
from pathlib import Path

def run_gaussian_local(gjf_path, g09_exe=r"C:\G09W\g09.exe"):
    """
    주어진 .gjf 파일을 Windows 로컬 Gaussian 09을 이용해 실행합니다.
    """
    if not os.path.exists(g09_exe):
        print(f"[Error] Gaussian executable not found at: {g09_exe}")
        print("Please check the path to your g09.exe")
        return False
        
    gjf_file = Path(gjf_path)
    if not gjf_file.exists():
        print(f"[Error] Input file not found: {gjf_path}")
        return False
        
    # 출력 파일 이름 설정 (.gjf -> .log)
    log_file = gjf_file.with_suffix('.log')
    
    # 실행 명령어 구성
    # Windows G09W command line execution: g09.exe input.gjf output.log
    cmd = [g09_exe, str(gjf_file), str(log_file)]
    
    print(f"[{time.strftime('%H:%M:%S')}] Starting Gaussian calculation for: {gjf_file.name}")
    print(f"Command: {' '.join(cmd)}")
    
    start_time = time.time()
    
    try:
        # subprocess.run waits for the process to finish
        process = subprocess.run(cmd, check=False, text=True, capture_output=True)
        
        elapsed_time = time.time() - start_time
        print(f"[{time.strftime('%H:%M:%S')}] Calculation finished in {elapsed_time:.1f} seconds.")
        
        # Check if the calculation completed normally by looking at the last few lines of the log
        if log_file.exists():
            with open(log_file, 'r', encoding='utf-8', errors='ignore') as f:
                lines = f.readlines()
                last_lines = "".join(lines[-10:])
                if "Normal termination" in last_lines:
                    print(f"[Success] Normal termination found in {log_file.name}")
                    return True
                else:
                    print(f"[Warning] Normal termination NOT found in {log_file.name}")
                    print("Check the log file for errors (e.g., convergence failure).")
                    return False
        else:
            print(f"[Error] Log file was not created: {log_file}")
            return False
            
    except Exception as e:
        print(f"[Exception] Failed to run Gaussian: {e}")
        return False

if __name__ == "__main__":
    # Test on one of the smallest molecules in the set to evaluate efficiency
    # SetA_OH_CBr is very small (CH3Br + OH-) and should compute extremely fast
    target_input = "data/raw/gaussian_inputs/SetA_OH_CBr_ts_guess.gjf"
    
    # Convert path to absolute to avoid working directory issues with Windows G09
    abs_target = os.path.abspath(target_input)
    
    print("--- Local Gaussian TS Calculation Test ---")
    run_gaussian_local(abs_target)

