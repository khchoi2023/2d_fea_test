# Python FEA von Mises Test Project

## 1. 프로젝트 개요

이 프로젝트는 Python으로 작성한 테스트용 선형 정적 유한요소해석(FEA) 예제 모음입니다.  
상용 FEA 프로그램 없이 `numpy`와 `matplotlib`를 사용하여 2D 및 3D 구조물의 변위와 von Mises 응력을 계산하고 시각화합니다.

프로젝트의 목적은 다음과 같습니다.

- FEA 기본 흐름 이해
- 강성행렬 조립 과정 학습
- 경계조건과 하중조건 적용 방법 확인
- 해석 결과를 이미지로 저장하고 비교

## 2. 프로그램 목적

- 선형 정적해석의 기본 개념을 학습하기 위한 예제 제공
- 2D/3D 구조해석 테스트 코드 제공
- 경계조건 표시 유무에 따른 결과 이미지 비교
- 추후 GUI, 자동 메쉬, 외부 형상 입력 등으로 확장 가능한 기반 코드 제공

## 3. 설치 방법

Python 3.10 이상이 설치되어 있다고 가정합니다.

### 방법 1: 일반 Python 환경에서 설치

```bash
pip install -r requirements.txt
```

### 방법 2: 가상환경 사용

프로젝트 루트에서 아래 배치파일을 사용할 수 있습니다.

- `00-1_create_venv.bat`
  `.venv` 가상환경 생성 후 `requirements.txt` 설치
- `00-2_activate_venv.bat`
  기존 `.venv` 가상환경 활성화

## 4. 실행 방법

Windows 탐색기에서 아래 배치파일을 더블클릭하여 실행할 수 있습니다.

### 가상환경 관련

- `00-1_create_venv.bat`
- `00-2_activate_venv.bat`

### 예제 1: 2D 외팔보

- `01-1_run_2d_cantilever.bat`
  경계조건 표시 없음
- `01-2_run_2d_cantilever_bc.bat`
  경계조건 표시 포함

### 예제 2: 2D 구멍 있는 평판

- `02-1_run_2d_plate_with_hole.bat`
  경계조건 표시 없음
- `02-2_run_2d_plate_with_hole_bc.bat`
  경계조건 표시 포함

### 예제 3: 3D 외팔보

- `03-1_run_3d_cantilever.bat`
  경계조건 표시 없음
- `03-2_run_3d_cantilever_bc.bat`
  경계조건 표시 포함

### 예제 4: L형 브래킷

- `04-1_run_l_bracket.bat`
  경계조건 표시 없음
- `04-2_run_l_bracket_bc.bat`
  경계조건 표시 포함

### 콘솔에서 직접 실행

```bash
python examples/01-1_2d_cantilever.py
python examples/01-2_2d_cantilever_bc.py
python examples/02-1_2d_plate_with_hole.py
python examples/02-2_2d_plate_with_hole_bc.py
python examples/03-1_3d_cantilever.py
python examples/03-2_3d_cantilever_bc.py
python examples/04-1_l_bracket.py
python examples/04-2_l_bracket_bc.py
```

## 5. 파일명 규칙

이 프로젝트는 파일명 규칙을 다음과 같이 사용합니다.

- `-1`
  경계조건이 이미지에 표시되지 않는 버전
- `-2`
  경계조건이 이미지에 표시되는 버전

예를 들어:

- `01-1_2d_cantilever.py`
  경계조건 표시 없는 2D 외팔보 해석 코드
- `01-2_2d_cantilever_bc.py`
  경계조건 표시 포함 2D 외팔보 해석 코드

## 6. 각 예제 설명

### 예제 1: 2D 외팔보 정적해석

- 해석 유형: 2D plane stress
- 형상: 직사각형 외팔보
- 특징:
  자유단 하중에 대한 최대 변위와 최대 von Mises 응력 계산
- 추가 출력:
  보 이론식 최대 처짐과 최대 굽힘응력 비교

### 예제 2: 2D 구멍 있는 평판 인장 정적해석

- 해석 유형: 2D plane stress
- 형상: 중앙 원형 구멍이 있는 평판
- 특징:
  구멍 주변 응력집중 확인
- 추가 출력:
  최대 von Mises 응력 위치 표시

### 예제 3: 3D 외팔보 정적해석

- 해석 유형: 3D 선형 정적해석
- 형상: 직육면체 외팔보
- 특징:
  저밀도 tetrahedral mesh 기반 3D 해석
- 추가 출력:
  3D 변위 및 von Mises 응력 확인

### 예제 4: L형 브래킷 정적해석

- 해석 유형: 2D plane stress
- 형상: L자 브래킷
- 특징:
  내부 코너 부근 응력집중 확인
- 추가 출력:
  변형 형상과 최대 응력 위치 표시

## 7. 결과 이미지 설명

실행 결과 이미지는 `results/` 폴더에 자동 저장됩니다.

### 2D 외팔보

- `01-1_2d_cantilever_von_mises.png`
- `01-1_2d_cantilever_deformation.png`
- `01-2_2d_cantilever_von_mises.png`
- `01-2_2d_cantilever_deformation.png`

### 2D 구멍 있는 평판

- `02-1_2d_plate_with_hole_von_mises.png`
- `02-2_2d_plate_with_hole_von_mises.png`

### 3D 외팔보

- `03-1_3d_cantilever_von_mises.png`
- `03-2_3d_cantilever_von_mises.png`

### L형 브래킷

- `04-1_l_bracket_von_mises.png`
- `04-1_l_bracket_deformation.png`
- `04-2_l_bracket_von_mises.png`
- `04-2_l_bracket_deformation.png`

경계조건이 포함된 `-2` 버전 이미지에서는 다음과 같이 표시됩니다.

- 고정 경계: 파란 사각형
- 하중 경계: 빨간 원
- 하중 방향: 빨간 화살표

## 8. 콘솔 출력 정보

각 예제는 실행 후 콘솔에 다음 정보를 출력합니다.

- 해석 대상
- 사용 재질
- 주요 치수
- 경계조건
- 하중조건
- 최대 변위
- 최대 von Mises 응력
- 결과 이미지 저장 위치

일부 예제는 추가 정보도 함께 출력합니다.

- 외팔보: 보 이론 최대 처짐, 최대 굽힘응력
- 구멍 있는 평판: 최대 응력 위치
- L형 브래킷: 최대 응력 위치

## 9. 현재 한계

- 테스트용 코드입니다.
- 상용 FEA 수준의 정확도와 기능을 목표로 하지 않습니다.
- 메쉬 품질과 요소 수에 따라 결과 차이가 발생할 수 있습니다.
- 2D는 CST 삼각형 요소, 3D는 단순 tetrahedral 요소를 사용합니다.
- 비선형 재료, 접촉, 동적해석, 대변형 기능은 포함하지 않습니다.

## 10. 향후 개선 방향

- GUI 추가
- STL/DXF 형상 입력
- Gmsh 연동
- 자동 메쉬 생성
- 재질 DB 추가
- 안전율 계산
- 보고서 PDF 자동 생성

## 11. 프로젝트 구조

```text
project_fea_von_mises/
|-- README.md
|-- requirements.txt
|-- common/
|   |-- __init__.py
|   |-- material.py
|   |-- fem_utils.py
|   |-- mesh_utils.py
|   `-- plot_utils.py
|-- examples/
|   |-- 01-1_2d_cantilever.py
|   |-- 01-2_2d_cantilever_bc.py
|   |-- 02-1_2d_plate_with_hole.py
|   |-- 02-2_2d_plate_with_hole_bc.py
|   |-- 03-1_3d_cantilever.py
|   |-- 03-2_3d_cantilever_bc.py
|   |-- 04-1_l_bracket.py
|   `-- 04-2_l_bracket_bc.py
|-- 00-1_create_venv.bat
|-- 00-2_activate_venv.bat
|-- 01-1_run_2d_cantilever.bat
|-- 01-2_run_2d_cantilever_bc.bat
|-- 02-1_run_2d_plate_with_hole.bat
|-- 02-2_run_2d_plate_with_hole_bc.bat
|-- 03-1_run_3d_cantilever.bat
|-- 03-2_run_3d_cantilever_bc.bat
|-- 04-1_run_l_bracket.bat
`-- 04-2_run_l_bracket_bc.bat
```
