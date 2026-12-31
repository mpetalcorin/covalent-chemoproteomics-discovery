FROM python:3.12-slim
WORKDIR /study
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY chemoproteomics chemoproteomics
COPY tests tests
CMD ["python","-m","chemoproteomics.run","--output","/study/results"]
