# ObjFind-M

ObjFind-M은 실험 데이터로부터 직접 포유류 세포의 대사 목표를 밝혀내기 위한 Python 프레임워크입니다.
세포가 최적화하는 것(성장이나 생산성 등)을 가정하는 대신, ObjFind-M은 플럭소믹스(fluxomic) 및 대사체학(metabolomic) 데이터셋을 사용하여 세포가 실제로 따르는 것으로 보이는 반응 수준의 목표를 추론합니다.

<img width="2666" height="1033" alt="New ObjFindCHO Methodology (13)" src="https://github.com/user-attachments/assets/d1b8a8cf-35bb-4ca5-b4be-9b30268c253c" />

우리는 바로 사용할 수 있는 두 가지 스크립트를 제공합니다:

- ObjFind-M CHOmpact.py → 작고 단순화된 CHO 세포 모델(“CHOmpact”)에서 실행되며, 해석하기 쉽고 테스트에 유용합니다.
- ObjFind-M iCHO2441.py → CHO 세포 대사의 전체 복잡성을 포착하기 위해 대규모 게놈 규모 모델(iCHO2441)에서 실행됩니다.


# 기능

- 발표된 플럭소믹스 및 대사체학 데이터를 읽습니다.
- 이 데이터를 대사 네트워크 모델에 맞춥니다.
- 세포가 대사를 어떻게 분배하는지 가장 잘 설명하는 “적합도 함수”(반응들의 가중치 집합)를 추론합니다.
- 순위가 매겨진 반응 계수와 예측된 플럭스를 엑셀 파일로 출력합니다.

이를 통해 다양한 조건에서 어떤 반응들(ATP 합성효소, TCA 회로 단계, 또는 지질 셔틀 등)이 세포 목표에 가장 핵심적인지 확인할 수 있습니다.

# 실행 방법

1. Python 3와 다음 라이브러리들이 설치되어 있는지 확인하세요:
   - COBRApy
   - Pyomo
   - pandas
   - NumPy
   - Ipopt와 같은 솔버.
2. 각 스크립트 상단의 CONFIG 섹션을 조정하여 모델 파일, 교환 데이터, 세포 내 플럭스 데이터 및 매핑 파일을 지정하세요.
3. "ObjFind-M CHOmpact.py" 또는 "ObjFind-M iCHO2441.py"를 실행하세요.
4. 결과는 엑셀 파일(계수 및 플럭스)로 저장됩니다.
   
# 저장소 내용
- ObjFind-M CHOmpact.py – 축소된 CHOmpact 모델을 사용한 실행 예제.
- ObjFind-M iCHO2441.py – iCHO2441 게놈 규모 모델을 사용한 실행 예제.
- 매핑 및 데이터 파일 (엑셀 시트) – 실험 데이터를 모델 반응에 연결합니다.


# 인용
이 코드를 사용하는 경우 다음을 인용해 주세요:
Morrissey et al. (2025). Inferring the Metabolic Objectives of Mammalian Cell Culture through Inverse Modeling of Metabolomics and Fluxomics.
