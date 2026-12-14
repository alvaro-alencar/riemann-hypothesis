# Etapa 140 — Economia logarítmica na cauda positiva dos trios por amplitude de fronteira

14/12/2026. HEAD inicial c4f47ab84a6ee4682064c026ddff842619396337, main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35 (commit cab7e815b196141927deb0db14c96c5bd9d8a7af), 134, 138–139. A 139 usa a exclusão geométrica l>=r², mas descarta o pequeno tamanho da amplitude imediatamente abaixo dessa fronteira. Nesta rodada conservamos ambos. Não é uma nova cota da massa total de E_Q.

## 1. Cota pontual refinada

Notação: L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H, janela aberta; Q_z é o primorial até z>=2. U_{3,>Y} é H^-1 sum W Delta_+ restrita a t=a²pq coprimo a Q_z, p<q primos, a=r s l com r<s<l primos distintos, l>Y>=z. Delta=A(t)-m(a,pq)A(pq), como na 134. Defina R=max(z,sqrt(Y)). Obtemos, reutilizando a entrada de incidência 134(5), uniformemente em Y>=z>=2,

    U_{3,>Y} << [1+log(R²/Y)]/(L² R² log R Y log Y) + n^(-1/4000).   (1)

Em particular para Y>=z²,

    U_{3,>Y} << 1/(L² Y² (log Y)²) + n^(-1/4000).                  (2)

Isto economiza um fator log Y na parte principal da cota 139(6), não no erro de potência. Para z~D log n e Y=z², o principal passa de O_D(L^-6/log L) a O_D(L^-6/(log L)²). Não se assume RH; a entrada interna 110/134 ainda não tem revisão independente.

Prova: para a<=n^.001, a localização 134 implica erro zero fora de p in (n/a²,n], e p>a, q>p, pq>=a² quando o erro não é nulo e n é suficientemente grande. A 139(4) fornece Delta_+ <=4 log(r²/l)_+, e positividade exige l<r². A contagem de pares da 134 seção 3, com h=H, fornece O(H log(2a)/(a² L²)+n^(25/26+2/60+o(1))). Multiplique pela amplitude, e por sup W<=15/8. Somar o termo de erro sobre a<=n^.001 custa O(n^(25/26+2/60+.001-1+o(1))) depois de dividir por H: log(r²/l)_+ <=2log a=n^o(1). A cauda a>n^.001 é O(n^-1/4000) pela 134, sem precisar da fórmula geométrica quando pq<a². Assim

    U_{3,>Y} << L^-2 S(z,Y) + n^-1/4000,
    S(z,Y)=sum_{z<r<s<l, l>Y, l<r²} log(r s l) log(r²/l)/(r² s² l²).

A série tem termos não negativos e converge absolutamente. Como s<l<r², log(r s l)<=5log r. Também r>R. Relaxando as restrições de s,l apenas na majorante e preservando a amplitude via log(r²/l)<=log(r²/Y),

    S(z,Y) << (sum_{l>Y} 1/l²) sum_{r>R} [log(r²/Y)/r³],

pois sum_{s>r}1/s² << 1/(r log r), cancelando log r. Todas as somas externas são sobre primos. TNP/Chebyshev e partição diádica dão sum_{l>Y}1/l² << 1/(Y log Y). Para o segundo fator, no bloco 2^j R<r<=2^(j+1)R, log(r²/Y)<=log(R²/Y)+2(j+1)log 2 e a soma de r^-3 é O(2^-2j/(R² log R)). Somar j>=0 dá O((1+log(R²/Y))/(R² log R)). Isso prova (1) e (2), sem uso de assíntota para pares primos em janela curta.

## 2. Limite da majorante em série (não de U)

Para Y>=z² e Y suficientemente grande, a ordem de S(z,Y) é precisamente

    S(z,Y) asymp 1/(Y² (log Y)²),                                  (3)

uniforme em z. O superior já foi provado. Para o inferior, restrinja r a (2sqrt Y,3sqrt Y), s a (4sqrt Y,5sqrt Y), l a (Y,2Y). Para Y>25 a ordenação é válida; r>z, l<r² e log(r²/l)>=log 2. Em cada tripla log(r s l) asymp log Y e r² s² l² asymp Y^4. Pelo TNP global existem >>sqrt Y/log Y primos em cada uma das duas primeiras caixas e >>Y/log Y na terceira, independentemente. O produto dá >>Y²/(log Y)^3 triplas. Isso prova o inferior de (3). Não prova um inferior para U_{3,>Y}, que depende de p,q e da janela e pode ser muito menor. A perda log Y da 139 vinha de substituir a amplitude por log a: na fronteira dominante r~sqrt Y, l~Y, log(r²/l)=O(1) enquanto log a~log Y. Melhorar (2) por outro fator exigiria usar mais do suporte em q/p, a distribuição de pares primos ou cancelamento assinado; (3) só bloqueia a melhoria da ordem desta série positiva.

## 3. Fontes e experimento

Conferidas visualmente: Granville–Ramaré, Explicit bounds on exponential sums and the scarcity of squarefree binomial coefficients, Teorema 9, p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf (k=2: y^(19/24)x^(1/12)); Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305, eq.1.1 e 1.4, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A cota de incidência 134(5) foi relida, não auditada integralmente.

Código triple_boundary_weight_test.js, corpo run executado em V8 nesta rodada antes de publicar. Peneira até 100000, 9592 primos. Avalia a série truncada S e a antiga série com (log a)^2 no numerador, preservando a mesma região r<s<l<r². As somas internas em s usam somas de cauda de 1/s², log s/s² e (log s)^2/s². Em 15 casos pequenos, compara com enumeração direta das triplas (contagem inteira exata; somas em ponto flutuante com tolerância relativa 10^-12). As contagens grandes são obtidas por agregação, não por enumeração individual de cada tripla. Os valores são somente descritivos; a truncagem é fixa, não um teste de limite assintótico nem de U em janelas.

Saída:
```json
{
  "cap": 100000,
  "primes": 9592,
  "directChecks": 15,
  "rows": [
    {
      "Y": 64,
      "z": 8,
      "count": 144618867333,
      "scaledNew": 0.4200718063877465,
      "scaledOld": 1.3614759907865452,
      "oldOverNew": 13.47917041891645
    },
    {
      "Y": 256,
      "z": 16,
      "count": 144618849573,
      "scaledNew": 0.6591168832079644,
      "scaledOld": 1.9854530927782956,
      "oldOverNew": 16.70369852090804
    },
    {
      "Y": 1024,
      "z": 32,
      "count": 144618156272,
      "scaledNew": 0.8966227075508859,
      "scaledOld": 2.4434701549027453,
      "oldOverNew": 18.889600211882758
    },
    {
      "Y": 4096,
      "z": 64,
      "count": 144591409106,
      "scaledNew": 1.0386527618905017,
      "scaledOld": 2.731492031972888,
      "oldOverNew": 21.874405808976963
    },
    {
      "Y": 16384,
      "z": 128,
      "count": 143523332796,
      "scaledNew": 1.1549953645472106,
      "scaledOld": 2.919876270302241,
      "oldOverNew": 24.53226820691386
    }
  ]
}
```

## 4. Decisão e limites

Conservar a amplitude da fronteira em vez de somente excluir o suporte impossível. A economia é real na cauda Y>=z², mas a ordem da massa positiva total dos trios permanece a mesma. Não houve melhoria de R_Q nem de E_Q/H<2, certificação Lean, revisão independente ou reivindicação de novidade científica. Legendre e RH permanecem abertas. Sem force, merge, PR upstream, build remoto solicitado ou gasto externo.
