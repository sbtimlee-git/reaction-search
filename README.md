# Reaction Condition & Result Search — ChemSketch Integrated

`sbtimlee-git/chemsketch` 2D 화학 구조 편집기와 공개 반응 데이터베이스(ORD / USPTO 10,000+건) 및 실시간 Europe PMC 문헌 보완 검색을 연동해, Starting Material과 Product로 반응 조건(촉매, 시약, 용매, 온도, 시간, 분위기)과 결과(수율, 출처, 실험 절차)를 검색하는 웹 앱입니다.

## 주요 기능
- **ChemSketch 2D 구조 편집기 임베드 연동** (`static/chemsketch/`, `static/index.html`)
  - 양방향 `postMessage` 브릿지(`chemsketch:ready`, `chemsketch:change`, `chemsketch:export`, `chemsketch:load`)
  - **단일 캔버스 반응 화살표(`→`) 자동 분리** (`POST /api/v1/parse-reaction-canvas`): 화살표 꼬리(SM)와 머리(Product)를 자동 분리해 원클릭 검색
  - 한 캔버스 다중 유기 반응물 자동 분리 및 무기염/카운터이온 자동 제거
- **4단계 계층 검색 + 인메모리 캐시 (`app/search_engine.py`, `app/reaction_classifier.py`)**:
  1. `Exact Match` (`InChIKey` / `InChIKey-14`)
  2. `Substructure Match` (RDKit `HasSubstructMatch`)
  3. `Reaction Core Match` (SMARTS 기반 12대 유기합성 변환 분류 + RDKit `CreateDifferenceFingerprintForReaction`)
  4. `Similarity Search` (Morgan FP `ECFP4`, C++ `BulkTanimotoSimilarity`)
- **조건별 그룹화 요약 & 내보내기**:
  - 촉매 + 용매 조합별 보고 건수, 최고/평균 수율, 평균 온도/시간 요약 + ORD 원시 SMILES 명칭 정규화
  - Excel/ELN 호환 **CSV(UTF-8 BOM)** 및 **JSON** 다운로드
- **실시간 문헌 보완 검색 (`app/literature_fallback.py`)**:
  - PubChem PUG REST + Europe PMC REST API로 관련 논문 초록과 조건 힌트(수율·온도·시간·촉매·용매) 추출 (`POST /api/v1/literature-search`)

---

## Ubuntu 실행 방법

### 방법 1. Python 원클릭 실행 (Docker 불필요)

```bash
# 1. 필수 패키지 설치 (최초 1회)
sudo apt-get update && sudo apt-get install -y python3-venv libxrender1 libxext6

# 2. 클론 및 실행 (가상환경 생성 + 패키지 설치 + 공개 ORD 1만 건 적재 + 서버 시작)
git clone https://github.com/sbtimlee-git/reaction-search.git
cd reaction-search
./scripts/run_ubuntu.sh
```
* 샘플 데이터만 빠르게 테스트: `LOAD_ORD=0 ./scripts/run_ubuntu.sh`
* 포트 변경: `PORT=8080 ./scripts/run_ubuntu.sh`

### 방법 2. Docker 실행 (Ubuntu 서버 추천)

```bash
git clone https://github.com/sbtimlee-git/reaction-search.git
cd reaction-search
docker compose up --build -d
```
* 로그 확인: `docker compose logs -f`
* 종료: `docker compose down`

### 웹 브라우저 접속
* **같은 PC / WSL2**: `http://localhost:8000`
* **같은 네트워크의 다른 PC**: Ubuntu에서 `hostname -I`로 IP 확인 후 `http://<Ubuntu-IP>:8000` (방화벽 사용 시 `sudo ufw allow 8000/tcp`)

---

## 대용량 데이터 확장 & PostgreSQL 마이그레이션

```bash
# 추가 ORD/USPTO 데이터셋 자동 탐색 배치 적재 (예: 10개 샤드 x 2,000건)
python3 -m etl.ord_loader --discover 10 --limit 2000

# PostgreSQL 16 실행 및 데이터 이관 (선택)
docker compose --profile postgres up -d
pip install "psycopg[binary]>=3.2"
DATABASE_URL=postgresql://reactions:reactions@localhost:5432/reactions \
  python3 -m etl.migrate_to_postgres --sqlite data/reactions.db
```
